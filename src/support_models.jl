# Models of the local-support distribution used in Appendix 1.
#
# Singleton + geometric: a fraction s of regional links has K = 1; for K = 2..N the frequency
# declines geometrically, P(K = k | K ≥ 2) ∝ r^(k−2). s is the observed singleton fraction and r
# the maximum-likelihood decay of the truncated geometric tail (equivalently, the r whose tail
# mean matches the observed mean of K among non-singleton links).

"""Truncated geometric probabilities r^0, r^1, … over M classes, normalised."""
function geometric(r, M)
    M == 1 && return [1.0]
    r == 0 && return vcat(1.0, zeros(M - 1))
    r == 1 && return fill(1 / M, M)
    v = exp.(log(r) .* (0:M-1)); v ./ sum(v)
end

"""Mean offset (0-based) of the truncated geometric over M classes."""
function meanoffset(r, M)
    r == 0 && return 0.0
    r == 1 && return (M - 1) / 2
    t = log(r)
    abs(M * t) < 0.01 && return (M - 1) / 2 + (M^2 - 1) * t / 12 - (Float64(M)^4 - 1) * t^3 / 720
    r / (1 - r) - M * exp(M * t) / (-expm1(M * t))
end

"""Decay r whose truncated geometric over M classes has mean offset `target` (bisection)."""
function estimate_r(target, M)
    M == 1 && return NaN
    target <= 0 && return 0.0
    target >= (M - 1) / 2 && return 1.0
    lo, hi = 0.0, 1.0
    for _ in 1:55
        mid = (lo + hi) / 2
        if meanoffset(mid, M) < target; lo = mid; else; hi = mid; end
    end
    (lo + hi) / 2
end

"""Probabilities of K = 1..N under singleton + geometric with parameters s, r."""
singleton_geometric_pmf(s, r, N) = vcat(s, (1 - s) .* geometric(r, N - 1))

"""Fit singleton + geometric to support values K (1..N). Returns s, r, probabilities, log-likelihood."""
function fit_singleton_geometric(K, N)
    counts = [count(==(k), K) for k in 1:N]; L = sum(counts); rep = L - counts[1]
    s = counts[1] / L
    r = N <= 2 || rep == 0 ? NaN : estimate_r(sum((0:N-2) .* counts[2:end]) / rep, N - 1)
    p = vcat(s, (1 - s) .* geometric(isnan(r) ? 1.0 : r, N - 1))
    ll = sum(counts[k] * log(p[k]) for k in 1:N if counts[k] > 0)
    (s=s, r=r, p=p, loglik=ll)
end

"""Expected share of regional links retained at m = 0..N for a support distribution p over 1..N."""
retention_curve(p, N) = [sum(p[k] * survive(N, m, k) for k in 1:N) for m in 0:N]

"""Gap error (pp) of a modelled support distribution against the empirical one, at m in gap_levels(N)."""
function gap_errors(p_model, p_empirical, N)
    a = retention_curve(p_model, N); b = retention_curve(p_empirical, N)
    [100(a[m+1] - b[m+1]) for m in gap_levels(N)]
end

"""Total variation distance between two distributions on the same support."""
total_variation(p, q) = sum(abs.(p .- q)) / 2

# ----------------------------------------------------------------------------
# Probability models for K given n co-occurrence sites
# ----------------------------------------------------------------------------

const LOGFACT = cumsum(vcat(0.0, log.(1:20000)))
logchoose(n, k) = LOGFACT[n+1] - LOGFACT[k+1] - LOGFACT[n-k+1]
logistic(x) = 1 / (1 + exp(-x))
logit(p) = log(p / (1 - p))
logsumexp(a, b) = (m = max(a, b); m == -Inf ? -Inf : m + log(exp(a - m) + exp(b - m)))

binomial_logpmf(n, k, p) = logchoose(n, k) + k * log(p) + (n - k) * log1p(-p)

"""Beta-binomial log-probability with mean mu and concentration phi (alpha = mu·phi, beta = (1−mu)·phi)."""
function betabinomial_logpmf(n, k, mu, phi)
    a = mu * phi; b = (1 - mu) * phi
    v = logchoose(n, k)
    for i in 0:k-1; v += log(a + i); end
    for i in 0:n-k-1; v += log(b + i); end
    for i in 0:n-1; v -= log(a + b + i); end
    v
end

"""Two-class mixture: a pair is high-probability (p2) with weight w, otherwise low-probability (p1)."""
twoclass_logpmf(n, k, w, p1, p2) = logsumexp(log(w) + binomial_logpmf(n, k, p2), log1p(-w) + binomial_logpmf(n, k, p1))

"""Minimise f by the Nelder–Mead simplex method from x0."""
function nelder_mead(f, x0; step=0.5, iterations=4000, tolerance=1e-10)
    d = length(x0)
    simplex = [copy(float.(x0))]
    for j in 1:d
        x = copy(float.(x0)); x[j] += step; push!(simplex, x)
    end
    values = f.(simplex)
    for _ in 1:iterations
        o = sortperm(values); simplex = simplex[o]; values = values[o]
        abs(values[end] - values[1]) <= tolerance * (abs(values[1]) + tolerance) && break
        centroid = sum(simplex[1:d]) / d
        xr = centroid .+ (centroid .- simplex[end]); fr = f(xr)
        if fr < values[1]
            xe = centroid .+ 2 .* (centroid .- simplex[end]); fe = f(xe)
            fe < fr ? (simplex[end] = xe; values[end] = fe) : (simplex[end] = xr; values[end] = fr)
        elseif fr < values[d]
            simplex[end] = xr; values[end] = fr
        else
            xc = centroid .+ 0.5 .* (simplex[end] .- centroid); fc = f(xc)
            if fc < values[end]
                simplex[end] = xc; values[end] = fc
            else
                for j in 2:d+1
                    simplex[j] = simplex[1] .+ 0.5 .* (simplex[j] .- simplex[1]); values[j] = f(simplex[j])
                end
            end
        end
    end
    i = argmin(values); (x=simplex[i], value=values[i])
end

"""Best of several Nelder–Mead runs (each restarted once from its own optimum)."""
function minimise(f, starts)
    best = nothing
    for s in starts
        r = nelder_mead(f, s); r = nelder_mead(f, r.x; step=0.1)
        (best === nothing || r.value < best.value) && (best = r)
    end
    best
end

# ----------------------------------------------------------------------------
# Random site removal for pairs
# ----------------------------------------------------------------------------

"""Probabilities that j = 0..n of a pair's n co-occurrence sites remain when N − m of N sites are kept."""
function remaining_sites(N, m, n)
    keep = N - m
    [j <= keep && n - j <= m ? exp(logchoose(n, j) + logchoose(N - n, keep - j) - logchoose(N, keep)) : 0.0 for j in 0:n]
end

"""
Expected share of regional links retained at m = 0..N when each pair is realised with probability
`prealised(j)` given j co-occurrence sites (j = 0..n). `ns` are the pairs' co-occurrence counts.
"""
function model_retention(ns, N, prealised)
    full = sum(prealised(n)[n+1] for n in ns)
    [sum(sum(remaining_sites(N, m, n) .* prealised(n)) for n in ns) / full for m in 0:N]
end

# ----------------------------------------------------------------------------
# Support of known links conditioned on total support M (exact)
# ----------------------------------------------------------------------------

"""
Expected number of links with K = k (k = 1..max C) when link i has weight w[i][k] for K = k and the
K are conditioned to sum to M. Exact: forward and backward convolutions with rescaling.
"""
function conditional_frequencies(w::Vector{Vector{Float64}}, M)
    L = length(w)
    # Exponential tilting w[k]·θ^k leaves the distribution given ΣK = M unchanged; θ is chosen so
    # that the independent tilted links have expected total M, which keeps the convolutions stable.
    tilted(lt) = [begin
        lw = log.(wi) .+ lt .* (1:length(wi)); q = exp.(lw .- maximum(lw)); q ./ sum(q)
    end for wi in w]
    lo, hi = -50.0, 50.0
    for _ in 1:100
        mid = (lo + hi) / 2
        sum(sum((1:length(q)) .* q) for q in tilted(mid)) > M ? (hi = mid) : (lo = mid)
    end
    w = tilted((lo + hi) / 2)
    conv(prev, wi) = begin
        nxt = zeros(M + 1)
        for t in 0:M, k in 1:min(length(wi), t)
            prev[t-k+1] > 0 && (nxt[t+1] += wi[k] * prev[t-k+1])
        end
        mx = maximum(nxt); mx > 0 ? nxt ./ mx : nxt
    end
    F = Vector{Vector{Float64}}(undef, L + 1); F[1] = vcat(1.0, zeros(M))
    for i in 1:L; F[i+1] = conv(F[i], w[i]); end
    B = Vector{Vector{Float64}}(undef, L + 2); B[L+2] = vcat(1.0, zeros(M))
    for i in L:-1:1; B[i+1] = conv(B[i+2], w[i]); end
    @assert F[L+1][M+1] > 0 "Total support M is not attainable"
    expected = zeros(maximum(length, w))
    for i in 1:L
        pk = zeros(length(w[i]))
        for k in eachindex(w[i])
            t = M - k; t < 0 && continue
            g = 0.0
            for a in 0:t
                g += F[i][a+1] * B[i+2][t-a+1]
            end
            pk[k] = w[i][k] * g
        end
        expected[eachindex(pk)] .+= pk ./ sum(pk)
    end
    expected
end
