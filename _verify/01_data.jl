# TEMPORARY. Compares data/standardised/ with the inputs RALSA used for the article
# (outputs/support_prediction_zero/confirmed/inputs). Delete _verify/ before release.
#
#   julia --project=. _verify/01_data.jl

using CSV, DataFrames
const HERE = normpath(joinpath(@__DIR__, ".."))
const RALSA = normpath(joinpath(HERE, ".."))
const OLD = joinpath(RALSA, "outputs", "support_prediction_zero", "confirmed", "inputs")
const DATASETS = ["Quercus", "Nahuel", "Salix_Galpar", "Gottin_HP", "Gottin_PP",
                  "Garraf_HP", "Garraf_PP", "Garraf_PP2", "Olot", "Montseny"]

rd(p) = CSV.read(p, DataFrame; types=String)
occ = rd(joinpath(HERE, "data/standardised/occurrences.csv")); occ = occ[occ.uncertain .== "false", :]
ints = rd(joinpath(HERE, "data/standardised/interactions.csv"))

rows = NamedTuple[]
for ds in DATASETS
    o = occ[occ.dataset .== ds, :]; i = ints[ints.dataset .== ds, :]
    new_occ = Set(zip(o.site, o.species, o.guild))
    new_int = Set(zip(i.site, i.consumer, i.resource))
    # co-occurrences: every consumer–resource pair sharing a site
    new_co = Set{NTuple{3,String}}()
    for g in groupby(o, :site)
        for c in g.species[g.guild .== "consumer"], r in g.species[g.guild .== "resource"]
            push!(new_co, (g.site[1], c, r))
        end
    end
    a = rd(joinpath(OLD, ds * "_occupancy.csv")); b = rd(joinpath(OLD, ds * "_interactions.csv"))
    c = rd(joinpath(OLD, ds * "_cooccurrences.csv"))
    old_occ = Set(zip(a.site, a.species, a.trophic_level)); old_int = Set(zip(b.site, b.consumer, b.resource))
    old_co = Set(zip(c.site, c.consumer, c.resource))
    for (what, n, o_) in [("occupancy", new_occ, old_occ), ("interactions", new_int, old_int),
                          ("cooccurrences", new_co, old_co)]
        push!(rows, (dataset=ds, table=what, new=length(n), ralsa=length(o_),
                     only_new=length(setdiff(n, o_)), only_ralsa=length(setdiff(o_, n))))
        for x in first(collect(setdiff(n, o_)), 3); println("  $ds $what only new: $x"); end
        for x in first(collect(setdiff(o_, n)), 3); println("  $ds $what only RALSA: $x"); end
    end
end
res = DataFrame(rows)
show(res; allrows=true); println()
mkpath(joinpath(HERE, "_verify", "reports"))
CSV.write(joinpath(HERE, "_verify", "reports", "01_data.csv"), res)
ok = all(res.only_new .== 0) && all(res.only_ralsa .== 0)
println(ok ? "IDENTICAL: all tables match RALSA's confirmed inputs" : "DIFFERENCES FOUND")
