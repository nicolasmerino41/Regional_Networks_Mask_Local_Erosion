# Appendix 1: letting the interaction probability vary among pairs.
#
#   julia --project=. analysis/appendix1/02_pair_variable.jl
#
# Fitted by maximum likelihood to K given n for every co-occurring pair (K = 0 included), separately
# for each dataset:
#   binomial      one probability p for all pairs (baseline)
#   beta-binomial p varies among pairs following a beta distribution (mean mu, concentration phi)
#   two-class     a share w of pairs interacts with probability p2, the rest with p1 < p2
# Each model's implied distribution of K among realised links and its expected retention of
# regional links under random site removal are compared with the data (gap error, pp, over
# m = 0..⌊0.8N⌋).
#
# Output: results/appendix1/pair_variable.csv (one row per dataset and model)

include(joinpath(@__DIR__, "..", "..", "src", "RegionalNetworks.jl"))
using .RegionalNetworks, CSV, DataFrames, Statistics

pairs = load_result("networks", "pairs"; types=Dict(:consumer => String, :resource => String))

"""Log-likelihood summed over (n, K) classes with their counts."""
loglik(cells, logpmf) = sum(c.count * logpmf(c.n, c.K) for c in eachrow(cells))

rows = NamedTuple[]
for ds in DATASETS
    q = pairs[pairs.dataset .== ds, :]; N = only(unique(q.N))
    cells = combine(groupby(q, [:n, :K]), nrow => :count)
    Kr = Int.(q.K[q.K .> 0]); ns = Int.(q.n)
    pbar = sum(q.K) / sum(q.n)

    models = Dict{String,Any}()
    models["binomial"] = (pars=(p=pbar,), k=1, logpmf=(n, k) -> binomial_logpmf(n, k, pbar))

    bb = minimise(x -> -loglik(cells, (n, k) -> betabinomial_logpmf(n, k, logistic(x[1]), exp(x[2]))),
                  [[logit(pbar), log(c)] for c in (0.5, 2.0, 10.0)])
    mu, phi = logistic(bb.x[1]), exp(bb.x[2])
    models["beta-binomial"] = (pars=(mu=mu, phi=phi), k=2, logpmf=(n, k) -> betabinomial_logpmf(n, k, mu, phi))

    tc = minimise(x -> -loglik(cells, (n, k) -> twoclass_logpmf(n, k, logistic(x[1]), logistic(x[2]), logistic(x[3]))),
                  [[logit(w), logit(pbar / 3), logit(min(0.95, 3pbar))] for w in (0.1, 0.3, 0.5)])
    w, p1, p2 = logistic.(tc.x)
    p1 > p2 && ((p1, p2) = (p2, p1); w = 1 - w)
    models["two-class"] = (pars=(w=w, p1=p1, p2=p2), k=3, logpmf=(n, k) -> twoclass_logpmf(n, k, w, p1, p2))

    empirical = [mean(Kr .== k) for k in 1:N]
    emp_ret = [mean(survive(N, m, k) for k in Kr) for m in 0:N]
    base = loglik(cells, models["binomial"].logpmf)
    for name in ["binomial", "beta-binomial", "two-class"]
        md = models[name]
        ll = loglik(cells, md.logpmf)
        # implied distribution of K among realised links
        freq = zeros(N)
        for n in ns, k in 1:n
            freq[k] += exp(md.logpmf(n, k))
        end
        freq ./= sum(freq)
        ret = model_retention(ns, N, j -> [1 - exp(md.logpmf(i, 0)) for i in 0:j])
        err = [100(ret[m+1] - emp_ret[m+1]) for m in gap_levels(N)]
        push!(rows, (dataset=ds, model=name, parameters=md.k, log_likelihood=ll, AIC=2md.k - 2ll,
            delta_loglik_vs_binomial=ll - base,
            p=get(md.pars, :p, NaN), mu=get(md.pars, :mu, NaN), phi=get(md.pars, :phi, NaN),
            w=get(md.pars, :w, NaN), p1=get(md.pars, :p1, NaN), p2=get(md.pars, :p2, NaN),
            observed_singleton=empirical[1], expected_singleton=freq[1],
            total_variation=total_variation(freq, empirical),
            gap_mae=mean(abs.(err)), gap_signed_mean=mean(err)))
    end
    println(ds, " done"); flush(stdout)
end
d = DataFrame(rows)
d.delta_AIC = d.AIC .- [minimum(d.AIC[d.dataset .== ds]) for ds in d.dataset]
save_result("appendix1", "pair_variable", d)
show(d[:, [:dataset, :model, :delta_loglik_vs_binomial, :delta_AIC, :expected_singleton, :observed_singleton, :total_variation, :gap_mae]];
     allrows=true); println()
