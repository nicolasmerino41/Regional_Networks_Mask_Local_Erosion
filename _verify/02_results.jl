# TEMPORARY. Compares results/ with the RALSA outputs behind the article.
# Delete _verify/ before release.
#
#   julia --project=. _verify/02_results.jl
#
# For each comparison: rows matched on key columns, and the largest absolute difference in every
# shared numeric column. Writes _verify/reports/02_results.csv.

include(joinpath(@__DIR__, "..", "src", "RegionalNetworks.jl"))
using .RegionalNetworks, CSV, DataFrames, Statistics, Random

const RALSA = normpath(joinpath(ROOT, ".."))
old(path; kw...) = CSV.read(joinpath(RALSA, path), DataFrame; validate=false, kw...)
new(folder, name; kw...) = load_result(folder, name; kw...)
S = Dict(:consumer => String, :resource => String, :site => String, :species => String)

report = NamedTuple[]
function compare(label, a, b, keys; rename_b=Dict{Symbol,Symbol}(), tolerance=1e-9, oldfile="")
    b = rename(b, rename_b...)
    j = innerjoin(a, b; on=keys, makeunique=true)
    matched = nrow(j) == nrow(a) == nrow(b)
    worst = 0.0; worst_col = ""
    for c in names(a)
        Symbol(c) in keys && continue
        c2 = c * "_1"
        c2 in names(j) || continue
        x = j[!, c]; y = j[!, c2]
        (eltype(x) <: Union{Missing,Number} && eltype(y) <: Union{Missing,Number}) || begin
            all(isequal.(x, y)) || (worst = Inf; worst_col = c); continue
        end
        d = maximum(abs.(coalesce.(Float64.(coalesce.(x, NaN)) .- Float64.(coalesce.(y, NaN)), 0.0)); init=0.0)
        d = isnan(d) ? 0.0 : d
        d > worst && (worst = d; worst_col = c)
    end
    status = !matched ? "ROWS DIFFER" : worst == 0 ? "identical values" : worst <= tolerance ? "within $(tolerance)" : "DIFFERS"
    push!(report, (comparison=label, rows_new=nrow(a), rows_ralsa=nrow(b), rows_matched=nrow(j),
                   max_abs_difference=worst, worst_column=worst_col, status=status, ralsa_file=oldfile))
    println(rpad(label, 34), rpad(status, 18), " max|Δ|=", worst, " ", worst_col)
end
function compare_hash(label, newpath, oldpath)
    a = sha256file(joinpath(RESULTS, newpath)); b = sha256file(joinpath(RALSA, oldpath))
    push!(report, (comparison=label, rows_new=0, rows_ralsa=0, rows_matched=0, max_abs_difference=a == b ? 0.0 : NaN,
                   worst_column="", status=a == b ? "byte-identical" : "HASH DIFFERS", ralsa_file=oldpath))
    println(rpad(label, 34), a == b ? "byte-identical" : "HASH DIFFERS")
end

F2 = "ManuscriptFiguresFinal2/data/"
pairs = new("networks", "pairs"; types=S)
compare("pairs", pairs, old("outputs/support_prediction_zero/confirmed/pairs.csv"; types=S),
        [:dataset, :consumer, :resource]; oldfile="outputs/support_prediction_zero/confirmed/pairs.csv")
compare("retention curves", new("retention", "curves"), old(F2 * "curves.csv"), [:dataset, :m]; oldfile=F2 * "curves.csv")
compare("mean gaps", new("retention", "gaps"), old(F2 * "gaps.csv"), [:dataset]; oldfile=F2 * "gaps.csv")
compare("support frequencies", new("retention", "support"), old(F2 * "support.csv"), [:dataset, :K]; oldfile=F2 * "support.csv")
sk = "outputs/statistical description of local support/support_skewness/stage_changes_unweighted_CO.csv"
compare("skewness", select(new("skewness", "skewness"), :dataset, :species, :cooccurrence, :local_support),
        old(sk), [:dataset]; rename_b=Dict(:species_unweighted => :species), tolerance=1e-12, oldfile=sk)

# Null model, (a) implementation: rerun with RALSA's link order -> must equal RALSA exactly.
ralsa_pairs = old("outputs/support_prediction_zero/confirmed/pairs.csv"; types=S)
rerun = NamedTuple[]
for (di, ds) in enumerate(DATASETS)
    p = ralsa_pairs[(ralsa_pairs.dataset .== ds) .& (ralsa_pairs.K .> 0), :]
    N = only(unique(p.N)); K = Int.(p.K); C = Int.(p.n); L = length(K); M = sum(K)
    coeff = gap_coefficients(N); D, P = table(C, M); rng = MersenneTwister(731113 + di)
    freq = zeros(5000, N); ng = zeros(5000)
    for b in 1:5000
        for k in draw(rng, C, M, D, P); freq[b, k] += 1 / L; end
        ng[b] = 100sum(freq[b, :] .* coeff)
    end
    push!(rerun, (dataset=ds, empirical_singleton=100mean(K .== 1), null_singleton=100mean(freq[:, 1]),
                  singleton_lo=100quantile(freq[:, 1], 0.025), singleton_hi=100quantile(freq[:, 1], 0.975),
                  empirical_gap=mean_gap(K, N), null_gap=mean(ng), gap_lo=quantile(ng, 0.025), gap_hi=quantile(ng, 0.975)))
end
compare("null, RALSA link order", DataFrame(rerun), old(F2 * "known_null.csv"), [:dataset]; tolerance=1e-12, oldfile=F2 * "known_null.csv")
# (b) this repository's null (sorted link order): same model, different random draws.
nn = select(new("known_link_null", "summary"), :dataset, :empirical_singleton, :null_singleton, :singleton_lo,
            :singleton_hi, :empirical_gap, :null_gap, :gap_lo, :gap_hi)
for cols in ([:empirical_singleton, :empirical_gap], [:null_singleton, :null_gap], [:singleton_lo, :singleton_hi, :gap_lo, :gap_hi])
    compare("null, repo order: " * join(string.(cols), ","), select(nn, :dataset, cols...),
            select(old(F2 * "known_null.csv"), :dataset, cols...), [:dataset]; tolerance=1.2, oldfile=F2 * "known_null.csv")
end
es = "outputs/null_effect_sizes/known_null_effect_sizes.csv"
compare("null effect sizes vs Python (MC)",
        select(new("known_link_null", "summary"), :dataset, :singleton_difference, :gap_difference, :singleton_ses, :gap_ses),
        old(es), [:dataset]; rename_b=Dict(:singleton_diff_pp => :singleton_difference, :gap_diff_pp => :gap_difference,
                                          :singleton_SES => :singleton_ses, :gap_SES => :gap_ses), tolerance=1.0, oldfile=es)

compare_hash("removal orders", "removal/removal_orders.csv", "DoesDegreeDistributionChange/removal_transitions/outputs/removal_orders.csv")
compare_hash("group definitions", "species/group_definitions.csv", F2 * "group_definitions.csv")
compare_hash("groups (Fig. 4B)", "species/groups.csv", F2 * "groups.csv")
rc = "outputs/remnant_group_composition/remnant_group_composition_by_guild.csv"
compare("composition (Fig. 4C) vs Python",
        select(filter(r -> r.removal in (0.0, 0.4, 0.8), new("species", "composition")), :dataset, :guild, :removal, :connected, :specialist_share,
               :former_generalists_among_specialists, :specialist_to_specialist, :generalist_to_specialist,
               :specialist_to_generalist, :generalist_to_generalist),
        old(rc), [:dataset, :guild, :removal];
        rename_b=Dict(:n_active => :connected, :share_spec_now => :specialist_share,
                      :specnow_from_gen => :former_generalists_among_specialists, :c_ss => :specialist_to_specialist,
                      :c_gs => :generalist_to_specialist, :c_sg => :specialist_to_generalist, :c_gg => :generalist_to_generalist),
        tolerance=1e-12, oldfile=rc)

# Fig. S1 points: RALSA computes them inside the figure script from pairs.csv
pts = NamedTuple[]
for ds in DATASETS
    q = ralsa_pairs[(ralsa_pairs.dataset .== ds) .& (ralsa_pairs.K .> 0), :]
    for guild in [:consumer, :resource], v in groupby(q, guild)
        push!(pts, (dataset=ds, guild=String(guild), species=string(v[1, guild]), degree=nrow(v), mean_support=mean(v.K)))
    end
end
compare("support vs degree (Fig. S1)", new("species", "support_vs_degree"; types=S), DataFrame(pts),
        [:dataset, :guild, :species]; tolerance=1e-12, oldfile="(recomputed as in build_figures.jl)")

if isfile(joinpath(RESULTS, "degree", "summary_proportions.csv"))
    compare("degree CCDF (Fig. 4A)", new("degree", "ccdf_garraf_pp2"), old(F2 * "degree_curves.csv"),
            [:dataset, :guild, :replicate, :removal, :degree]; tolerance=1e-12, oldfile=F2 * "degree_curves.csv")
    DM = "DoesDegreeDistributionChange/degree_model_selection/outputs/"
    compare("family selection (Fig. S2)", new("degree", "summary_proportions"), old(DM * "summary_proportions.csv"),
            [:removal, :model]; rename_b=Dict(:communities => :datasets), oldfile=DM * "summary_proportions.csv")
    compare("selected families + KS", select(new("degree", "selected"), Not(:actual_removal)),
            select(old(DM * "selected_results.csv"), Not([:community, :actual_removal])), [:dataset, :removal];
            tolerance=1e-9, oldfile=DM * "selected_results.csv")
    compare("all degree fits", select(new("degree", "fits"), :dataset, :removal, :replicate, :model, :log_likelihood, :AIC, :AIC_weight, :KS_D, :KS_p),
            select(old(DM * "fit_diagnostics.csv"), :dataset, :removal, :replicate, :model, :log_likelihood, :AIC, :AIC_weight, :KS_D, :KS_p),
            [:dataset, :removal, :replicate, :model]; tolerance=1e-9, oldfile=DM * "fit_diagnostics.csv")
end

r = DataFrame(report)
mkpath(joinpath(ROOT, "_verify", "reports"))
CSV.write(joinpath(ROOT, "_verify", "reports", "02_results.csv"), r)
