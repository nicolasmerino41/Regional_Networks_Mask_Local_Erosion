# Every number quoted in the main text, recomputed from results/.
#
#   julia --project=. analysis/08_reported_numbers.jl
#
# Output: results/reported_numbers.csv (statement, value, as reported, source table).
# Averages across datasets give each dataset equal weight; within a dataset, guilds are
# averaged first, also with equal weight.

include(joinpath(@__DIR__, "..", "src", "RegionalNetworks.jl"))
using .RegionalNetworks, CSV, DataFrames, Statistics, Printf

rows = NamedTuple[]
report(statement, value, text, source) = push!(rows, (statement=statement, value=value, as_text=text, source=source))
r1(x) = @sprintf("%.1f", x); r0(x) = @sprintf("%.0f", x)

# Fig. 2: regional–local gap
g = load_result("retention", "gaps")
report("Mean regional–local gap, smallest dataset (pp)", minimum(g.mean_gap), r1(minimum(g.mean_gap)), "retention/gaps.csv")
report("Mean regional–local gap, largest dataset (pp)", maximum(g.mean_gap), r1(maximum(g.mean_gap)), "retention/gaps.csv")
net = load_result("networks", "summary")
gs = innerjoin(g[:, [:dataset, :mean_gap]], net[:, [:dataset, :singleton_percent]], on=:dataset)
rg = cor(gs.mean_gap, gs.singleton_percent)
report("Correlation across datasets of mean gap with % links recorded at one site (Pearson r)", rg,
       @sprintf("%.2f", rg), "retention/gaps.csv, networks/summary.csv")

# Fig. 3B: skewness transitions
s = load_result("skewness", "skewness")
report("Datasets where co-occurrence is more skewed than occupancy", count(s.cooccurrence .> s.species),
       string(count(s.cooccurrence .> s.species)), "skewness/skewness.csv")
report("Datasets where local support is more skewed than co-occurrence", count(s.local_support .> s.cooccurrence),
       string(count(s.local_support .> s.cooccurrence)), "skewness/skewness.csv")
report("Datasets where skewness increases at both steps", count(s.increases_at_both_steps),
       string(count(s.increases_at_both_steps)), "skewness/skewness.csv")

# Fig. 3C–D: known-link null
n = load_result("known_link_null", "summary")
report("Singleton excess over null mean, average (pp)", mean(n.singleton_difference), r1(mean(n.singleton_difference)), "known_link_null/summary.csv")
report("Singleton excess over null mean, minimum (pp)", minimum(n.singleton_difference), r1(minimum(n.singleton_difference)), "known_link_null/summary.csv")
report("Singleton excess over null mean, maximum (pp)", maximum(n.singleton_difference), r1(maximum(n.singleton_difference)), "known_link_null/summary.csv")
report("Datasets with empirical gap below the null 95% interval", count(n.gap_below_interval),
       string(count(n.gap_below_interval)), "known_link_null/summary.csv")
report("Gap deficit below null mean, average (pp)", -mean(n.gap_difference), r1(-mean(n.gap_difference)), "known_link_null/summary.csv")
report("Gap deficit below null mean, minimum (pp)", -maximum(n.gap_difference), r1(-maximum(n.gap_difference)), "known_link_null/summary.csv")
report("Gap deficit below null mean, maximum (pp)", -minimum(n.gap_difference), r1(-minimum(n.gap_difference)), "known_link_null/summary.csv")

report("Datasets with Gini of K above the null 95% interval", count(n.gini_above_interval),
       string(count(n.gini_above_interval)), "known_link_null/summary.csv")
report("Gini of K above null mean, average", mean(n.empirical_gini .- n.null_gini),
       @sprintf("%.3f", mean(n.empirical_gini .- n.null_gini)), "known_link_null/summary.csv")
report("Datasets with top-10% support share above the null 95% interval", count(n.top10_above_interval),
       string(count(n.top10_above_interval)), "known_link_null/summary.csv")
report("Top-10% support share above null mean, average (pp)", mean(n.empirical_top10 .- n.null_top10),
       r1(mean(n.empirical_top10 .- n.null_top10)), "known_link_null/summary.csv")

# Fig. S2: family selection
sel = load_result("degree", "selected")
base = Dict(r.dataset => r.best_model for r in eachrow(sel[sel.removal .== 0, :]))
for f in [0.4, 0.8]
    v = sel[sel.removal .== f, :]
    same = count(base[r.dataset] == r.best_model for r in eachrow(v))
    report("Datasets keeping their initial family at $(Int(100f))% removal", same, string(same), "degree/selected.csv")
end

# Fig. 4B: species still connected at 80% removal
gr = load_result("species", "groups")
per = combine(groupby(gr, [:dataset, :guild, :removal, :group]), :active_fraction => mean => :v)
per = combine(groupby(per, [:dataset, :removal, :group]), :v => mean => :v)
for grp in ["Generalists", "Specialists"]
    v = mean(per.v[(per.removal .== 0.8) .& (per.group .== grp)])
    report("$grp still connected at 80% removal (%)", 100v, r0(100v), "species/groups.csv")
end

# Fig. 4C: composition of connected species
c = load_result("species", "composition")
nanmean(x) = (y = filter(!isnan, x); isempty(y) ? NaN : mean(y))
cd = combine(groupby(c, [:dataset, :removal]), :specialist_share => nanmean => :share,
             :former_generalists_among_specialists => nanmean => :former)
for f in [0.0, 0.8]
    v = mean(cd.share[cd.removal .== f])
    report("Connected species currently specialists at $(Int(100f))% removal (%)", 100v, r0(100v), "species/composition.csv")
end
for f in [0.4, 0.8]
    v = mean(cd.former[cd.removal .== f])
    report("Former generalists among current specialists at $(Int(100f))% removal (%)", 100v, r0(100v), "species/composition.csv")
end
v = cd.former[cd.removal .== 0.8]
report("Former generalists among specialists at 80%, lowest dataset (%)", 100minimum(v), r0(100minimum(v)), "species/composition.csv")
report("Former generalists among specialists at 80%, highest dataset (%)", 100maximum(v), r0(100maximum(v)), "species/composition.csv")

d = DataFrame(rows)
save_result("", "reported_numbers", d)
show(d[:, [:statement, :as_text]]; allrows=true, truncate=90); println()
