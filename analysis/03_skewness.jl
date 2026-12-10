# Skewness of species occupancy, co-occurrence and local support (Fig. 3B).
#
#   julia --project=. analysis/03_skewness.jl
#
# Skewness is the third central moment divided by the cubed standard deviation (population
# moments). The three distributions describe different populations:
#   species       number of sites occupied by each species (both guilds, unweighted)
#   cooccurrence  n for every consumer–resource pair sharing at least one site, linked or not
#   local_support K for every regional link (K > 0)
#
# Output: results/skewness/skewness.csv

include(joinpath(@__DIR__, "..", "src", "RegionalNetworks.jl"))
using .RegionalNetworks, CSV, DataFrames, Statistics

pairs = load_result("networks", "pairs"; types=Dict(:consumer => String, :resource => String))
occurrences = read_table("occurrences"); interactions = read_table("interactions")

rows = NamedTuple[]
for ds in DATASETS
    net = load_network(ds; occurrences, interactions)
    q = pairs[pairs.dataset .== ds, :]
    occupancy = [length(unique(g.site)) for g in groupby(net.occurrences, [:guild, :species])]
    a, b, c = skewness(occupancy), skewness(q.n[q.n .> 0]), skewness(q.K[q.K .> 0])
    push!(rows, (dataset=ds, species=a, cooccurrence=b, local_support=c,
                 change_species_to_cooccurrence=b - a, change_cooccurrence_to_support=c - b,
                 increases_at_both_steps=a < b < c))
end
d = DataFrame(rows)
save_result("skewness", "skewness", d)
show(d; allrows=true); println()
