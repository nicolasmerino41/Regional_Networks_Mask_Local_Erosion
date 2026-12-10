# Appendix 1: can a standard distribution family describe K?
#
#   julia --project=. analysis/appendix1/05_support_families.jl
#
# Five families are fitted by maximum likelihood to the local support K of regional links, on
# 1..N (src/degree_families.jl): power law, truncated power law, discrete log-normal, exponential
# and singleton + geometric. For every family the Kolmogorov–Smirnov D is compared with a
# parametric bootstrap (999 replicates); a family is compatible with a dataset when p ≥ 0.05.
#
# Output: results/appendix1/support_families.csv (dataset × family: log-likelihood, AIC, AIC weight,
# KS D, bootstrap p, compatible)

include(joinpath(@__DIR__, "..", "..", "src", "RegionalNetworks.jl"))
using .RegionalNetworks, CSV, DataFrames, Statistics, Random

const MODELS = ["Power_law", "Cutoff_power_law", "Discrete_lognormal", "Exponential", "Singleton_geometric"]
const NAMES = ["Power law", "Truncated power law", "Log-normal", "Exponential", "Singleton + geometric"]
const BOOTSTRAP = 999
const SEED = 20261030

pairs = load_result("networks", "pairs"; types=Dict(:consumer => String, :resource => String))
rng = MersenneTwister(SEED)
rows = NamedTuple[]
for ds in DATASETS
    q = pairs[(pairs.dataset .== ds) .& (pairs.K .> 0), :]; N = only(unique(q.N))
    counts = [count(==(k), q.K) for k in 1:N]
    fits = [fit(counts, m) for m in MODELS]
    aic = [f.aic for f in fits]; w = exp.(-0.5 .* (aic .- minimum(aic))); w ./= sum(w)
    for (i, f) in enumerate(fits)
        b = bootstrap(counts, MODELS[i], f, rng, BOOTSTRAP)
        push!(rows, (dataset=ds, N=N, L=sum(counts), family=NAMES[i], log_likelihood=f.ll, AIC=f.aic,
            AIC_weight=w[i], KS_D=f.D, KS_p=b.p, compatible=b.p >= 0.05, boundary=f.boundary))
    end
    println(ds, " done"); flush(stdout)
end
d = DataFrame(rows)
save_result("appendix1", "support_families", d)
println(combine(groupby(d, :family), :compatible => sum => :compatible_datasets))
println("datasets with no compatible family: ",
        [ds for ds in DATASETS if !any(d.compatible[d.dataset .== ds])])
