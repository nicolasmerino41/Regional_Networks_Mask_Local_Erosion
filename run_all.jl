# Reproduce every result, figure and table of the article, in order.
#
#   julia --project=. run_all.jl              # everything
#   julia --project=. run_all.jl appendix1    # only steps whose path contains "appendix1"
#
# Each step runs in its own Julia process, exactly as when it is run by hand. The run stops at
# the first failing step. A timing summary is written to results/run_all_log.csv.

using Dates

const ROOT = @__DIR__
const STEPS = [
    "analysis/00_standardise.jl",
    "analysis/01_networks.jl",
    "analysis/02_retention.jl",
    "analysis/03_skewness.jl",
    "analysis/04_known_link_null.jl",
    "analysis/05_removal_orders.jl",
    "analysis/06_species_level.jl",
    "analysis/07_degree_distributions.jl",
    "analysis/08_reported_numbers.jl",
    "analysis/appendix1/01_single_p.jl",
    "analysis/appendix1/02_pair_variable.jl",
    "analysis/appendix1/03_singleton_geometric.jl",
    "analysis/appendix1/04_total_support.jl",
    "analysis/appendix1/05_support_families.jl",
    "analysis/appendix1/06_reported_numbers.jl",
    "figures/build_figures.jl",
]

selected = isempty(ARGS) ? STEPS : filter(s -> any(occursin(a, s) for a in ARGS), STEPS)
isempty(selected) && error("No step matches $(ARGS)")
julia = Base.julia_cmd()
log = Tuple{String,Float64}[]
started = now()
for step in selected
    println("\n▶ ", step); flush(stdout)
    t = @elapsed run(`$julia --project=$ROOT $(joinpath(ROOT, step))`)
    push!(log, (step, t))
    println("✓ ", step, " (", round(t; digits=1), " s)"); flush(stdout)
end
mkpath(joinpath(ROOT, "results"))
open(joinpath(ROOT, "results", "run_all_log.csv"), "w") do io
    println(io, "step,seconds")
    foreach(((s, t),) -> println(io, s, ",", round(t; digits=1)), log)
end
println("\nDone: ", length(log), " steps in ", canonicalize(round(now() - started, Second)))
