# Expected retention of species, regional links and local support under random site removal
# (Fig. 2). These are exact expectations, not simulations.
#
#   julia --project=. analysis/02_retention.jl
#
# Outputs in results/retention/:
#   curves.csv          share retained at every m = 0..N (species, regional links, local support)
#   gaps.csv            mean regional–local gap per dataset, m/N ≤ 0.8 in steps of one site
#   support.csv         frequency of K among regional links
#   support_classes.csv percentage of regional links with K = 1, 2, 3–4, 5–8, ≥9

include(joinpath(@__DIR__, "..", "src", "RegionalNetworks.jl"))
using .RegionalNetworks, CSV, DataFrames, Statistics

pairs = load_result("networks", "pairs"; types=Dict(:consumer => String, :resource => String))
occurrences = read_table("occurrences"); interactions = read_table("interactions")

curves = NamedTuple[]; gaps = NamedTuple[]; support = NamedTuple[]; classes = NamedTuple[]
const CLASSES = [("1", 1, 1), ("2", 2, 2), ("3-4", 3, 4), ("5-8", 5, 8), ("9+", 9, typemax(Int))]

for ds in DATASETS
    p = pairs[(pairs.dataset .== ds) .& (pairs.K .> 0), :]
    N = only(unique(p.N)); K = Int.(p.K); L = length(K); M = sum(K)
    net = load_network(ds; occurrences, interactions)
    occupancy = [length(g.site) for g in groupby(net.occurrences, [:guild, :species])]

    regional = [mean(survive(N, m, k) for k in K) for m in 0:N]
    for m in 0:N
        push!(curves, (dataset=ds, m=m, N=N, removal=m / N, regional=regional[m+1],
                       species=mean(survive(N, m, k) for k in occupancy), local_support=1 - m / N))
    end
    gap = 100mean(regional[m+1] - (1 - m / N) for m in gap_levels(N))
    @assert gap ≈ mean_gap(K, N)
    push!(gaps, (dataset=ds, N=N, L=L, M=M, mean_gap=gap))
    for k in 1:N
        push!(support, (dataset=ds, K=k, frequency=mean(K .== k)))
    end
    for (label, lo, hi) in CLASSES
        push!(classes, (dataset=ds, N=N, class=label, percent=100mean(lo .<= K .<= hi)))
    end
end

save_result("retention", "curves", DataFrame(curves))
save_result("retention", "gaps", DataFrame(gaps))
save_result("retention", "support", DataFrame(support))
save_result("retention", "support_classes", DataFrame(classes))
show(DataFrame(gaps); allrows=true); println()
