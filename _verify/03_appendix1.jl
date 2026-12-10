# TEMPORARY. Compares results/appendix1/ with the RALSA / InteractionExtinctionDebt outputs
# behind Appendix 1. Delete _verify/ before release.
#
#   julia --project=. _verify/03_appendix1.jl

include(joinpath(@__DIR__, "..", "src", "RegionalNetworks.jl"))
using .RegionalNetworks, CSV, DataFrames, Statistics

const RALSA = normpath(joinpath(ROOT, ".."))
const SD = "outputs/statistical description of local support/"
old(path; kw...) = CSV.read(joinpath(RALSA, path), DataFrame; validate=false, kw...)
report = NamedTuple[]
function check(label, new, ref; tolerance=1e-9)
    d = maximum(abs.(Float64.(new) .- Float64.(ref)))
    status = d <= tolerance ? "within $(tolerance)" : "DIFFERS"
    push!(report, (comparison=label, max_abs_difference=d, status=status))
    println(rpad(label, 46), rpad(status, 16), " max|Δ|=", d)
end

# Singleton + geometric: own fit and transfer
f = load_result("appendix1", "singleton_geometric_fits"); e = load_result("appendix1", "singleton_geometric_errors")
t = old(SD * "parameter_transfer/summary.csv")
j = innerjoin(f, t; on=:dataset, makeunique=true); k = innerjoin(e, t; on=:dataset, makeunique=true)
check("s/r own fit: s", j.s, j.own_s); check("s/r own fit: r", j.r, j.own_r)
check("s/r transfer: mean s of other nine", j.transferred_s, j.transferred_s_1)
check("s/r transfer: mean r of other nine", j.transferred_r, j.transferred_r_1)
check("s/r own-fit gap MAE (pp)", k.own_fit_mae, k.own_fit_mae_pp)
check("s/r own-fit gap max error (pp)", k.own_fit_max, k.own_fit_maximum_absolute_error_pp)
check("s/r transferred gap MAE (pp)", k.transferred_mae, k.transferred_mae_pp)
check("s/r transferred gap max error (pp)", k.transferred_max, k.transferred_maximum_absolute_error_pp)
check("s/r transferred signed mean (pp)", k.transferred_signed_mean, k.transferred_signed_mean_error_pp)

# Total support: estimated M and the common model (the two-class model was refitted, not reproduced)
ts = load_result("appendix1", "total_support")
rf = old(SD * "opportunity_theory/known_link_estimated_M/regression_folds.csv"); rf = rf[rf.scenario .== "Proportional", :]
cs = old(SD * "opportunity_theory/known_link_estimated_M/comparison_summary.csv")
est = ts[(ts.model .== "common") .& (ts.M_source .== "estimated"), :]
m = innerjoin(est, rf; on=:dataset)
check("estimated M (rounded, within [L, ΣC])", m.M_used, m.predicted_M_used; tolerance=0)
# RALSA computed the error from the unrounded prediction; here it is the error of the M used
check("relative M error of the M used (%)", m.M_error_percent, 100 .* (m.predicted_M_used .- m.observed_M) ./ m.observed_M)
check("common, estimated M: mean gap MAE (pp)", [mean(est.gap_mae)],
      cs.mean_gap_mae_pp[(cs.model .== "Common") .& (cs.scenario .== "Known_Proportional")]; tolerance=1e-6)
obs = ts[(ts.model .== "common") .& (ts.M_source .== "observed"), :]
check("common, observed M: mean gap MAE (pp)", [mean(obs.gap_mae)],
      cs.mean_gap_mae_pp[(cs.model .== "Common") .& (cs.scenario .== "Observed_M")]; tolerance=1e-6)

mkpath(joinpath(ROOT, "_verify", "reports"))
CSV.write(joinpath(ROOT, "_verify", "reports", "03_appendix1.csv"), DataFrame(report))
