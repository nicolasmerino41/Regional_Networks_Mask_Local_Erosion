# Appendix 1: a single interaction probability (Galiana et al. 2024).
#
#   julia --project=. analysis/appendix1/01_single_p.jl
#
# Every co-occurring pair interacts at each of its n co-occurrence sites with the same probability
# p, so K ~ Binomial(n, p). p is calibrated so that the expected number of regional links,
# Σ (1 − (1 − p)^n) over all co-occurring pairs, equals the observed L.
#
# Compared with the data, among realised links (K ≥ 1):
#   * the share recorded at a single site;
#   * consistency, the mean of K/n (share of co-occurrence sites where the interaction was recorded);
#   * the expected share of regional links retained under random removal of m sites (exact: the
#     remaining co-occurrence sites of each pair are hypergeometric), and the resulting gap error.
#
# Outputs in results/appendix1/:
#   single_p.csv          per dataset: p, singleton and consistency, observed and expected, gap error
#   single_p_curves.csv   retention of regional links at every m, empirical and model

include(joinpath(@__DIR__, "..", "..", "src", "RegionalNetworks.jl"))
using .RegionalNetworks, CSV, DataFrames, Statistics

pairs = load_result("networks", "pairs"; types=Dict(:consumer => String, :resource => String))
rows = NamedTuple[]; curves = NamedTuple[]
for ds in DATASETS
    q = pairs[pairs.dataset .== ds, :]; N = only(unique(q.N))
    n = Int.(q.n); K = Int.(q.K); L = count(K .> 0)
    lo, hi = 1e-12, 1 - 1e-12
    for _ in 1:200
        p = (lo + hi) / 2
        sum(1 .- (1 - p) .^ n) > L ? (hi = p) : (lo = p)
    end
    p = (lo + hi) / 2
    realised = 1 .- (1 - p) .^ n
    singleton = sum(n .* p .* (1 - p) .^ (n .- 1)) / sum(realised)
    # E[K/n | K ≥ 1] = p / P(K ≥ 1), weighted by P(K ≥ 1): Σ p / Σ P(K ≥ 1)
    consistency = sum(fill(p, length(n))) / sum(realised)
    Kr = K[K .> 0]; nr = n[K .> 0]
    model = model_retention(n, N, j -> [1 - (1 - p)^i for i in 0:j])
    empirical = [mean(survive(N, m, k) for k in Kr) for m in 0:N]
    err = [100(model[m+1] - empirical[m+1]) for m in gap_levels(N)]
    for m in 0:N
        push!(curves, (dataset=ds, m=m, removal=m / N, empirical=empirical[m+1], single_p=model[m+1]))
    end
    push!(rows, (dataset=ds, N=N, pairs=length(n), L=L, p=p, expected_links=sum(realised),
        observed_singleton=mean(Kr .== 1), expected_singleton=singleton,
        observed_consistency=mean(Kr ./ nr), expected_consistency=consistency,
        gap_mae=mean(abs.(err)), gap_signed_mean=mean(err), gap_max=maximum(abs.(err)),
        underestimates_retention=all(err[2:end] .< 0)))
end
d = DataFrame(rows)
save_result("appendix1", "single_p", d)
save_result("appendix1", "single_p_curves", DataFrame(curves))
show(d[:, [:dataset, :p, :observed_singleton, :expected_singleton, :observed_consistency,
           :expected_consistency, :gap_mae, :underestimates_retention]]; allrows=true); println()
