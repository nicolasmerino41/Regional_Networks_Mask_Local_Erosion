# Random site-removal orders used by the species-level and degree-distribution analyses.
#
#   julia --project=. analysis/05_removal_orders.jl
#
# 100 uniformly random permutations of the sites of each dataset, from one random-number stream
# (MersenneTwister(20261028)) consumed in dataset order. Removing m sites removes the sites
# ranked 1..m.
#
# Output: results/removal/removal_orders.csv (dataset, replicate, rank, site)

include(joinpath(@__DIR__, "..", "src", "RegionalNetworks.jl"))
using .RegionalNetworks, CSV, DataFrames, Random

const REPLICATES = 100
const SEED = 20261028

occurrences = read_table("occurrences")
rng = MersenneTwister(SEED)
orders = NamedTuple[]
for ds in DATASETS
    o = occurrences[(occurrences.dataset .== ds) .& .!occurrences.uncertain, :]
    sites = sort(unique(o.site)); N = length(sites)
    for b in 1:REPLICATES
        for (rank, j) in enumerate(randperm(rng, N))
            push!(orders, (dataset=ds, replicate=b, rank=rank, site=sites[j]))
        end
    end
end
save_result("removal", "removal_orders", DataFrame(orders))
println("Wrote ", length(orders), " rows")
