# Appendix 1: every number quoted in the text, in the order it appears.
#
#   julia --project=. analysis/appendix1/06_reported_numbers.jl
#
# Output: results/appendix1/reported_numbers.csv (claim, value, source file)

include(joinpath(@__DIR__, "..", "..", "src", "RegionalNetworks.jl"))
using .RegionalNetworks, CSV, DataFrames, Statistics, Printf

sp = load_result("appendix1", "single_p")
pv = load_result("appendix1", "pair_variable")
sg = load_result("appendix1", "singleton_geometric_fits")
se = load_result("appendix1", "singleton_geometric_errors")
ts = load_result("appendix1", "total_support")
sf = load_result("appendix1", "support_families")

r2(x) = @sprintf("%.2f", x); r1(x) = @sprintf("%.1f", x); pc(x) = @sprintf("%.0f", 100x)
range(x, f) = f(minimum(x)) * "-" * f(maximum(x))
count10(b) = "$(count(b))/10"
pick(model) = pv[pv.model .== model, :]
bin, bb, tc = pick("binomial"), pick("beta-binomial"), pick("two-class")
obs2 = ts[(ts.model .== "two-class") .& (ts.M_source .== "observed"), :]
est2 = ts[(ts.model .== "two-class") .& (ts.M_source .== "estimated"), :]
estc = ts[(ts.model .== "common") .& (ts.M_source .== "estimated"), :]
obsc = ts[(ts.model .== "common") .& (ts.M_source .== "observed"), :]
fam = combine(groupby(sf, :dataset), :compatible => any => :any)

rows = [
    ("Single p: calibrated p", range(sp.p, r2), "single_p"),
    ("Single p: predicted share of realised links at one site (%)", range(sp.expected_singleton, pc), "single_p"),
    ("Observed share of realised links at one site (%)", range(sp.observed_singleton, pc), "single_p"),
    ("Single p underestimates consistency (mean K/n)", count10(sp.observed_consistency .> sp.expected_consistency), "single_p"),
    ("Single p underestimates retention at every m > 0", count10(sp.underestimates_retention), "single_p"),
    ("Single p: mean gap error (pp)", r2(mean(sp.gap_mae)), "single_p"),
    ("Beta-binomial: higher likelihood than one p", count10(bb.delta_loglik_vs_binomial .> 0), "pair_variable"),
    ("Two-class: higher likelihood than one p", count10(tc.delta_loglik_vs_binomial .> 0), "pair_variable"),
    ("Singleton + geometric: lower AIC than geometric (exponential on 1..N)",
        count10(sf.AIC[sf.family .== "Singleton + geometric"] .< sf.AIC[sf.family .== "Exponential"]), "support_families"),
    ("Beta-binomial: lower gap error than one p", count10(bb.gap_mae .< bin.gap_mae), "pair_variable"),
    ("Two-class: lower gap error than one p", count10(tc.gap_mae .< bin.gap_mae), "pair_variable"),
    ("Gap error, ML one p / beta-binomial / two-class (pp)",
        join(r2.(mean.([bin.gap_mae, bb.gap_mae, tc.gap_mae])), " / "), "pair_variable"),
    ("s/r own fit: mean gap error (pp)", r2(mean(se.own_fit_mae)), "singleton_geometric_errors"),
    ("s/r own fit: gap error range (pp)", range(se.own_fit_mae, r2), "singleton_geometric_errors"),
    ("s", range(sg.s, r2), "singleton_geometric_fits"),
    ("r", range(sg.r, r2), "singleton_geometric_fits"),
    ("Datasets with no compatible family", join(fam.dataset[.!fam.any], ";"), "support_families"),
    ("Datasets compatible per family",
        join(["$(k): $(count(sf.compatible[sf.family .== k]))" for k in unique(sf.family)], "; "), "support_families"),
    ("Transfer: mean gap error (pp)", r2(mean(se.transferred_mae)), "singleton_geometric_errors"),
    ("Transfer: gap error range (pp)", range(se.transferred_mae, r2), "singleton_geometric_errors"),
    ("Transfer: error increased", count10(se.transferred_mae .> se.own_fit_mae), "singleton_geometric_errors"),
    ("Transfer: largest error at any m (pp)", r1(maximum(se.transferred_max)), "singleton_geometric_errors"),
    ("Transfer: gap over / underestimated",
        "$(count(se.transferred_signed_mean .> 0)) / $(count(se.transferred_signed_mean .< 0))", "singleton_geometric_errors"),
    ("Two-class, observed M: mean gap error (pp)", r2(mean(obs2.gap_mae)), "total_support"),
    ("Common, observed M: mean gap error (pp)", r2(mean(obsc.gap_mae)), "total_support"),
    ("Two-class, observed M: total variation (%)", range(obs2.total_variation, pc), "total_support"),
    ("Two-class beats common given observed M", count10(obs2.gap_mae .< obsc.gap_mae), "total_support"),
    ("Estimated M: mean absolute error (%)", r1(mean(abs.(est2.M_error_percent))), "total_support"),
    ("Estimated M: largest absolute error (%)", r1(maximum(abs.(est2.M_error_percent))), "total_support"),
    ("Two-class, estimated M: mean gap error (pp)", r2(mean(est2.gap_mae)), "total_support"),
    ("Common, estimated M: mean gap error (pp)", r2(mean(estc.gap_mae)), "total_support"),
]
d = DataFrame(claim=first.(rows), value=getindex.(rows, 2), source=last.(rows))
save_result("appendix1", "reported_numbers", d)
show(d[:, [:claim, :value]]; allrows=true, truncate=120); println()
