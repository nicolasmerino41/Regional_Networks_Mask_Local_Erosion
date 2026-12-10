"""
RegionalNetworks: functions behind the analyses of
"Regional networks mask local erosion" (Merino, Araújo & Galiana).

Paths are always resolved relative to the repository root, `RegionalNetworks.ROOT`.
"""
module RegionalNetworks

using CSV, DataFrames, SHA, Statistics, LinearAlgebra, Random

const ROOT = normpath(joinpath(@__DIR__, ".."))
const RAW = joinpath(ROOT, "data", "raw")
const STANDARDISED = joinpath(ROOT, "data", "standardised")
const RESULTS = joinpath(ROOT, "results")

include("read_raw.jl")
include("networks.jl")
include("known_link_null.jl")
include("degree_families.jl")
include("support_models.jl")

sha256file(path) = bytes2hex(open(sha256, path))

"""Fail unless every file listed in data/checksums.csv has the recorded SHA-256."""
function check_raw_checksums()
    tab = CSV.read(joinpath(ROOT, "data", "checksums.csv"), DataFrame; types=String)
    for r in eachrow(tab)
        got = sha256file(joinpath(ROOT, "data", r.file))
        got == r.sha256 || error("Checksum mismatch for data/$(r.file)")
    end
    nrow(tab)
end

"""Read one standardised table (datasets, sites, species, occurrences, interactions)."""
read_table(name) = CSV.read(joinpath(STANDARDISED, name * ".csv"), DataFrame;
                            types=Dict(:site => String, :species => String, :consumer => String,
                                       :resource => String, :site_original => String,
                                       :species_original => String, :synonyms => String), validate=false)

"""Write a results table to results/<folder>/<name>.csv and return its path."""
function save_result(folder, name, df)
    dir = joinpath(RESULTS, folder); mkpath(dir)
    path = joinpath(dir, name * ".csv"); CSV.write(path, df); path
end

"""Read a results table written by an earlier analysis script."""
load_result(folder, name; kwargs...) = CSV.read(joinpath(RESULTS, folder, name * ".csv"), DataFrame; validate=false, kwargs...)

export DATASETS, ROOT, RAW, STANDARDISED, RESULTS, read_dataset, read_table,
       check_raw_checksums, sha256file, save_result, load_result,
       load_network, link_supports, survive, gap_levels, mean_gap, gap_coefficients, skewness,
       specialist_cutoff, gini, top10_share, table, draw, sampler_check, fit, bootstrap,
       geometric, estimate_r, singleton_geometric_pmf, fit_singleton_geometric, retention_curve,
       gap_errors, total_variation, logchoose, logistic, logit, binomial_logpmf, betabinomial_logpmf,
       twoclass_logpmf, minimise, remaining_sites, model_retention, conditional_frequencies

end
