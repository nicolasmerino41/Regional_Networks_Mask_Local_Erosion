# Co-occurring pairs and their local support, per dataset.
#
#   julia --project=. analysis/01_networks.jl
#
# Output: results/networks/pairs.csv — one row per consumer–resource pair that shares at least
# one site: N (sites), n (co-occurrence sites), K (sites where the interaction was recorded),
# realised (K > 0, i.e. a regional link). Also results/networks/summary.csv.

include(joinpath(@__DIR__, "..", "src", "RegionalNetworks.jl"))
using .RegionalNetworks, CSV, DataFrames

occurrences = read_table("occurrences"); interactions = read_table("interactions")
pairs = DataFrame(); summary = NamedTuple[]
for ds in DATASETS
    net = load_network(ds; occurrences, interactions)
    p = net.pairs; append!(pairs, p)
    q = p[p.realised, :]
    push!(summary, (dataset=ds, N=net.N,
                    consumers=length(unique(net.occurrences.species[net.occurrences.guild .== "consumer"])),
                    resources=length(unique(net.occurrences.species[net.occurrences.guild .== "resource"])),
                    cooccurring_pairs=nrow(p), L=nrow(q), M=sum(q.K),
                    singleton_percent=100count(==(1), q.K) / nrow(q)))
end
save_result("networks", "pairs", pairs)
save_result("networks", "summary", DataFrame(summary))
show(DataFrame(summary); allrows=true); println()
