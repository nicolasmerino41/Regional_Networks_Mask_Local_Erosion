# Appendix 1: how much of the K distribution follows from the known links and their total support.
#
#   julia --project=. analysis/appendix1/04_total_support.jl
#
# Each held-out dataset contributes only its known links, their co-occurrence counts C, and the
# total support M = ΣK (observed, or estimated). Support is allocated among known links, each with
# K ≥ 1, conditioned on ΣK = M; expected frequencies of K are exact (src/support_models.jl).
#
#   common      every link interacts with the same probability at each co-occurrence site
#               (uniform allocation given M; the known-link null of the main text)
#   two-class   pair-to-pair variation transferred from the other nine datasets. In each dataset a
#               two-class mixture is fitted by maximum likelihood to K given C among known links
#               (K ≥ 1): a share w of links interacts with log odds a + h, the rest with log odds a.
#               The held-out dataset takes the medians of w and h over the other nine (medians,
#               because the Garraf_PP2 fit runs to the boundary, w → 0 and h → ∞); its level a is
#               set by M
#
# Estimated M: M̂ = b·T, with T = ΣC over known links and b the least-squares slope through the
# origin of M on T across the other nine datasets; rounded and kept within [L, ΣC].
#
# Outputs in results/appendix1/:
#   total_support_fits.csv          two-class fit to known links in each dataset (w, a, h)
#   total_support.csv               per dataset and model × M source: M used, M error, singleton share,
#                                   total variation, gap error
#   total_support_frequencies.csv   expected and observed frequencies of K

include(joinpath(@__DIR__, "..", "..", "src", "RegionalNetworks.jl"))
using .RegionalNetworks, CSV, DataFrames, Statistics

pairs = load_result("networks", "pairs"; types=Dict(:consumer => String, :resource => String))

known = Dict(ds => begin
    q = pairs[(pairs.dataset .== ds) .& (pairs.K .> 0), :]
    (C=Int.(q.n), K=Int.(q.K), N=only(unique(q.N)))
end for ds in DATASETS)
totals = Dict(ds => (M=sum(known[ds].K), T=sum(known[ds].C)) for ds in DATASETS)

common_weights(C) = [[exp(logchoose(c, k)) for k in 1:c] for c in C]

"""Two-class weights for K = 1..c with p1 = logistic(a), p2 = logistic(a + h)."""
twoclass_weights(C, w, a, h) = [[w * exp(binomial_logpmf(c, k, logistic(a + h))) +
                                 (1 - w) * exp(binomial_logpmf(c, k, logistic(a))) for k in 1:c] for c in C]

"""Log-likelihood of K given C among known links under the two-class mixture truncated to K ≥ 1."""
function known_loglik(C, K, w, a, h)
    s = 0.0
    for (c, k) in zip(C, K)
        f(j) = w * exp(binomial_logpmf(c, j, logistic(a + h))) + (1 - w) * exp(binomial_logpmf(c, j, logistic(a)))
        s += log(f(k)) - log1p(-f(0))
    end
    s
end

fits = Dict(ds => begin
    C, K = known[ds]
    r = minimise(x -> -known_loglik(C, K, logistic(x[1]), x[2], exp(x[3])),
                 [[0.0, -2.0, log(h)] for h in (1.0, 2.0, 4.0)])
    (dataset=ds, w=logistic(r.x[1]), a=r.x[2], h=exp(r.x[3]), log_likelihood=-r.value)
end for ds in DATASETS)

"""Level a at which independent links (K ≥ 1) have expected total M."""
function calibrate_level(C, w, h, M)
    lo, hi = -20.0, 20.0
    for _ in 1:100
        a = (lo + hi) / 2
        total = sum(sum((1:length(v)) .* v) / sum(v) for v in twoclass_weights(C, w, a, h))
        total > M ? (hi = a) : (lo = a)
    end
    (lo + hi) / 2
end

rows = NamedTuple[]; frequencies = NamedTuple[]
for ds in DATASETS
    C, K, N = known[ds]; L = length(K); M = totals[ds].M
    others = filter(d -> d != ds, DATASETS)
    b = sum(totals[d].M * totals[d].T for d in others) / sum(totals[d].T^2 for d in others)
    Mhat = clamp(round(Int, b * totals[ds].T), L, sum(C))
    w = median(fits[d].w for d in others); h = median(fits[d].h for d in others)
    empirical = [mean(K .== k) for k in 1:N]
    for (source, Mu) in [("observed", M), ("estimated", Mhat)]
        for model in ["common", "two-class"]
            weights = model == "common" ? common_weights(C) : twoclass_weights(C, w, calibrate_level(C, w, h, Mu), h)
            e = conditional_frequencies(weights, Mu)
            p = zeros(N); p[eachindex(e)] .= e ./ L
            err = gap_errors(p, empirical, N)
            push!(rows, (dataset=ds, model=model, M_source=source, L=L, M_observed=M, M_used=Mu,
                M_error_percent=100(Mu - M) / M, transferred_w=w, transferred_h=h,
                observed_singleton=empirical[1], expected_singleton=p[1],
                total_variation=total_variation(p, empirical),
                gap_mae=mean(abs.(err)), gap_signed_mean=mean(err)))
            for k in 1:N
                push!(frequencies, (dataset=ds, model=model, M_source=source, K=k, expected=p[k], observed=empirical[k]))
            end
        end
    end
    println(ds, " done"); flush(stdout)
end
d = DataFrame(rows)
save_result("appendix1", "total_support_fits", DataFrame([fits[ds] for ds in DATASETS]))
save_result("appendix1", "total_support", d)
save_result("appendix1", "total_support_frequencies", DataFrame(frequencies))
println(combine(groupby(d, [:model, :M_source]), :gap_mae => mean, :total_variation => mean,
                :M_error_percent => (x -> mean(abs.(x))) => :mean_abs_M_error))
d.case = d.model .* "/" .* d.M_source
show(unstack(d, :dataset, :case, :gap_mae); allrows=true); println()
