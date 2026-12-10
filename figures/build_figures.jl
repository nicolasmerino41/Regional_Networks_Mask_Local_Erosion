# Figures and SI tables of the article, drawn from results/ (run the analysis scripts first).
#
#   julia --project=. figures/build_figures.jl                 # everything
#   julia --project=. figures/build_figures.jl figure2 tables  # a selection
#
# Outputs in figures/output/:
#   Figure1.png   conceptual retention curves (equal-dataset means, curvature exaggerated)
#   Figure2.png   retention curves, K distributions, support classes, mean gap
#   Figure3.png   skewness cartoon and data, known-link null for singletons and gap
#   Figure4.png   degree CCDF under removal, partners lost, composition of connected species
#   FigureS1.png  mean local support vs regional partners
#   FigureS2.png  selected degree-distribution family under removal
#   TableS_reference.png  selected family, parameters and KS fit per dataset and removal level
#   TableS_AIC.png        AIC of every family per dataset and removal level (winner highlighted)

include(joinpath(@__DIR__, "..", "src", "RegionalNetworks.jl"))
using .RegionalNetworks, CSV, DataFrames, Statistics, Printf, CairoMakie

const OUT = joinpath(@__DIR__, "output")
const BLUE = "#0072B2"; const ORANGE = "#D55E00"; const GREEN = "#009E73"; const PURPLE = "#882255"
mkpath(OUT)

set_theme!(Theme(font="Arial", fontsize=23,
                 Axis=(topspinevisible=false, rightspinevisible=false,
                       xgridvisible=false, ygridvisible=false,
                       titlesize=21, xticklabelsize=20, yticklabelsize=20)))

letter(cell, s) = Label(cell, s, font=:bold, fontsize=32, halign=:left, tellwidth=false, tellheight=false, padding=(-25, 0, 10, 0))
savefig(f, n) = save(joinpath(OUT, n * ".png"), f, px_per_unit=2)
label(ds) = replace(ds, "_" => " ")
nanmean(x) = (v = filter(!isnan, x); isempty(v) ? NaN : mean(v))

function interpolate(x, y, grid)
    [begin
        j = searchsortedlast(x, t)
        j == length(x) ? y[end] : y[j] + (y[j+1] - y[j]) * (t - x[j]) / (x[j+1] - x[j])
    end for t in grid]
end

"""Equal-dataset mean of a retention curve, interpolated on a common removal grid."""
meancurve(c, field, grid) = vec(mean(reduce(hcat,
    [interpolate(v.removal, v[!, field], grid) for v in groupby(sort(c, [:dataset, :m]), :dataset)]); dims=2))

function figure1()
    c = load_result("retention", "curves")
    grid = collect(0.0:0.002:1.0)
    r = Dict(f => meancurve(c, f, grid) for f in [:species, :regional, :local_support])
    # Curvature exaggerated to separate the curves in this conceptual panel; not empirical estimates.
    r[:regional] = r[:regional] .^ 0.82
    r[:species] = r[:species] .^ 0.65
    fig = Figure(size=(1500, 650), backgroundcolor=:white, figure_padding=(25, 30, 30, 20), font="Arial")
    ax = Axis(fig[1, 1], xticks=0:20:100, yticks=0:20:100,
        xticklabelsize=30, yticklabelsize=30, xgridvisible=false, ygridvisible=false,
        topspinevisible=false, rightspinevisible=false, spinewidth=2,
        xtickwidth=2, ytickwidth=2, xticksize=8, yticksize=8)
    band!(ax, 100grid, 100r[:local_support], 100r[:regional], color=(:gray40, 0.32))
    for (field, color) in [(:species, GREEN), (:regional, ORANGE), (:local_support, BLUE)]
        lines!(ax, 100grid, 100r[field], color=color, linewidth=7)
    end
    xlims!(ax, 0, 100); ylims!(ax, 0, 100)
    save(joinpath(OUT, "Figure1.png"), fig; px_per_unit=3)
end

function figure2()
    c = load_result("retention", "curves")
    h = load_result("retention", "support")
    g = sort(load_result("retention", "gaps"), :mean_gap)
    order = g.dataset

    f = Figure(size=(1800, 1200), figure_padding=(35, 30, 20, 25))
    top = GridLayout(2, 2; parent=f, bbox=Rect2f(110, 635, 1660, 520), width=1660, height=520)
    bottom = GridLayout(f[2, 1:2])
    rowsize!(f.layout, 1, Relative(0.49))
    colsize!(top, 1, Fixed(620)); colsize!(top, 2, Auto(false))
    colgap!(top, 65); colgap!(bottom, 65)

    ax = Axis(top[1, 1], xlabel="", ylabel="Retained (%)", xticks=0:20:100, yticks=0:20:100)
    grid = collect(0:0.01:1)
    for (field, color) in [(:species, GREEN), (:regional, BLUE)], ds in DATASETS
        v = sort(c[c.dataset .== ds, :], :m)
        lines!(ax, 100v.removal, 100v[!, field], color=(color, 0.22), linewidth=1.6)
    end
    for (field, color) in [(:species, GREEN), (:regional, BLUE), (:local_support, ORANGE)]
        lines!(ax, 100grid, 100meancurve(c, field, grid), color=color, linewidth=4)
    end
    xlims!(ax, 0, 100); ylims!(ax, 0, 101)
    letter(top[1, 1, TopLeft()], "A")
    axislegend(ax, [LineElement(color=z, linewidth=4) for z in [GREEN, BLUE, ORANGE]],
               ["Species", "Regional links", "Local support"], position=:lb, framevisible=false, labelsize=20)

    facets = GridLayout(top[1, 2]); colgap!(facets, 15); rowgap!(facets, 12)
    ymax = ceil(maximum(h.frequency) * 10) / 10
    for (i, ds) in enumerate(order)
        v = h[h.dataset .== ds, :]
        xmax = maximum(v.K[v.frequency .> 0])
        a = Axis(facets[cld(i, 5), mod1(i, 5)], title=label(ds), titlesize=15, xticklabelsize=14, yticklabelsize=14,
                 xticks=WilkinsonTicks(3), yticks=0:0.1:ymax, ytickformat=x -> [@sprintf("%.1f", z) for z in x])
        barplot!(a, v.K, v.frequency, color=BLUE, gap=0.1)
        xlims!(a, 0.5, xmax + 0.5); ylims!(a, 0, ymax)
        mod1(i, 5) != 1 && hideydecorations!(a)
    end
    Label(top[2, 1], "Sites removed (%)", fontsize=23)
    Label(top[2, 2], "Supporting sites (K)", fontsize=23, tellwidth=false)
    Label(facets[1:2, 0], "Proportion of regional links", rotation=pi / 2, fontsize=22)
    letter(top[1, 2, TopLeft()], "B")

    names = [label(r.dataset) * "  (N=$(r.N))" for r in eachrow(g)]
    a = Axis(bottom[1, 1], xlabel="Regional links (%)", yticks=(1:10, names), yreversed=true, xticks=0:25:100)
    bins = [(1, 1), (2, 2), (3, 4), (5, 8), (9, typemax(Int))]
    colors = [ORANGE, "#E69F00", "#56B4E9", BLUE, "#332288"]
    for (i, ds) in enumerate(order)
        v = h[h.dataset .== ds, :]; base = 0.0
        for (j, (lo, hi)) in enumerate(bins)
            value = 100sum(v.frequency[lo .<= v.K .<= hi])
            poly!(a, Rect2f(base, i - 0.36, value, 0.72), color=colors[j])
            base += value
        end
        @assert isapprox(base, 100; atol=1e-9)
    end
    xlims!(a, 0, 100); ylims!(a, 10.6, 0.4)
    letter(bottom[1, 1, TopLeft()], "C")
    Legend(bottom[2, 1], vcat([PolyElement(color=:transparent, strokewidth=0, patchsize=(0, 18))],
                              [PolyElement(color=x) for x in colors]),
           ["Local support", "1", "2", "3–4", "5–8", "≥9"], orientation=:horizontal, framevisible=false,
           labelsize=20, patchsize=(24, 18), patchlabelgap=5, colgap=16, halign=:center, tellwidth=false)

    b = Axis(bottom[1, 2], xlabel="Mean gap (percentage points)", yticks=(1:10, label.(order)), yreversed=true, xticks=0:5:20)
    for (i, r) in enumerate(eachrow(g))
        lines!(b, [0, r.mean_gap], [i, i], color=:gray85, linewidth=2)
        scatter!(b, [r.mean_gap], [i], color=BLUE, markersize=20)
        text!(b, r.mean_gap + 0.35, i; text=@sprintf("%.1f", r.mean_gap), align=(:left, :center), fontsize=20)
    end
    xlims!(b, 0, 22); ylims!(b, 10.6, 0.4)
    letter(bottom[1, 2, TopLeft()], "D")
    savefig(f, "Figure2")
end

function figure3()
    sk = load_result("skewness", "skewness")
    g = sort(load_result("retention", "gaps"), :mean_gap)
    s = load_result("known_link_null", "summary")

    f = Figure(size=(1700, 1100), figure_padding=(35, 30, 25, 25))
    rowgap!(f.layout, 35)
    top = GridLayout(f[1, 1]); colgap!(top, 65)
    bottom = GridLayout(f[2, 1]); colgap!(bottom, 65)
    colsize!(top, 1, Relative(0.50))

    # Conceptual panel on its own canvas so it does not inherit the dataset-label margin below.
    canvas = GridLayout(1, 1; parent=f, bbox=Rect2f(35, 640, 815, 435), width=815, height=435)
    cartoon = Axis(canvas[1, 1]); hidedecorations!(cartoon); hidespines!(cartoon)
    xlims!(cartoon, 0, 1); ylims!(cartoon, 0, 1)
    colors = [GREEN, BLUE, ORANGE]; starts = [0.065, 0.385, 0.705]
    decays = [[1.2, 3.0, 7.0], [7.0, 1.1, 8.0]]
    scale = 0.95; sx(x) = 0.525 + scale * (x - 0.525); sy(y) = 0.44 + scale * (y - 0.44)
    for col in 1:3
        cx = sx(starts[col] + 0.14)
        poly!(cartoon, Rect2f(cx - 0.14, 0.925, 0.28, 0.065), color=colors[col])
        text!(cartoon, cx, 0.9575; text=["Species", "Co-occurrence", "Local support"][col],
              align=(:center, :center), fontsize=21, font=:bold, color=:white)
    end
    for row in 1:2
        baseline = row == 1 ? 0.535 : 0.055
        text!(cartoon, sx(0.525), sy(row == 1 ? 0.90 : 0.425); text=row == 1 ? "Increasing skewness" : "Non-monotonic skewness",
              align=(:center, :center), fontsize=19scale)
        for col in 1:3
            t = collect(range(0, 1; length=180)); x = starts[col] .+ 0.28t; y = baseline .+ 0.32exp.(-decays[row][col] .* t)
            band!(cartoon, sx.(x), fill(sy(baseline), length(x)), sy.(y), color=(colors[col], 0.18))
            lines!(cartoon, sx.(x), sy.(y), color=colors[col], linewidth=4scale)
            lines!(cartoon, sx.([starts[col], starts[col] + 0.28]), fill(sy(baseline), 2), color=:gray65, linewidth=1.3scale)
            lines!(cartoon, fill(sx(starts[col]), 2), sy.([baseline, baseline + 0.32]), color=:gray65, linewidth=1.3scale)
        end
    end
    text!(cartoon, sx(0.012), sy(0.49); text="Frequency", rotation=pi / 2, align=(:center, :center), fontsize=22scale)
    text!(cartoon, sx(0.525), sy(-0.02); text="Number of sites", align=(:center, :bottom), fontsize=22scale)
    text!(cartoon, 0.0, 1.0; text="A", align=(:left, :top), font=:bold, fontsize=32)

    b = Axis(top[1, 2], ylabel="Skewness", xticks=(1:3, ["Species", "All co-occurrences", "Local support"]),
             xticklabelsize=20, xticklabelpad=10)
    for ds in DATASETS
        r = only(eachrow(sk[sk.dataset .== ds, :]))
        y = [r.species, r.cooccurrence, r.local_support]
        lines!(b, 1:3, y, color=(:gray55, 0.7), linewidth=2.3)
        scatter!(b, 1:3, y, color=[GREEN, BLUE, ORANGE], markersize=17)
    end
    xlims!(b, 0.85, 3.15)
    letter(top[1, 2, TopLeft()], "B")

    for (j, emp, mu, lo, hi, xlabel) in [
            (1, :empirical_singleton, :null_singleton, :singleton_lo, :singleton_hi, "Singleton links (%)"),
            (2, :empirical_gap, :null_gap, :gap_lo, :gap_hi, "Mean gap (percentage points)")]
        ax = Axis(bottom[1, j], xlabel=xlabel, yticks=(1:10, label.(g.dataset)))
        for (i, ds) in enumerate(g.dataset)
            r = only(eachrow(s[s.dataset .== ds, :]))
            lines!(ax, [r[lo], r[hi]], [i, i], color=BLUE, linewidth=6)
            scatter!(ax, [r[mu]], [i], color=BLUE, markersize=13)
            scatter!(ax, [r[emp]], [i], color=ORANGE, markersize=20)
        end
        ylims!(ax, 10.6, 0.4)
        letter(bottom[1, j, TopLeft()], j == 1 ? "C" : "D")
    end
    Legend(f[3, 1], [MarkerElement(color=ORANGE, marker=:circle, markersize=18), LineElement(color=BLUE, linewidth=6)],
           ["Empirical", "Null model: mean and 95% allocation interval"], orientation=:horizontal, framevisible=false, labelsize=21)
    rowgap!(f.layout, 1, 55)
    rowsize!(f.layout, 1, Relative(0.44))
    savefig(f, "Figure3")
end

function figure4()
    d = load_result("degree", "ccdf_garraf_pp2")
    g = load_result("species", "groups")
    comp = load_result("species", "composition")
    f = Figure(size=(1700, 700), figure_padding=(40, 30, 25, 20))
    colgap!(f.layout, 60)
    # Column widths are set after the axes exist (below).

    colors = ["#332288", GREEN, ORANGE]
    ax = Axis(f[1, 1], title="Garraf PP2 · consumers", xlabel="Regional partners", ylabel="P(degree ≥ x)", yscale=log10)
    lower = 1.0
    for (i, r) in enumerate([0.0, 0.4, 0.8])
        v = sort(combine(groupby(d[(d.guild .== "consumer") .& (d.removal .== r), :], :degree), :ccdf => mean => :ccdf), :degree)
        use = [k for k in 1:nrow(v) if v.ccdf[k] > 0 && (k == 1 || k == nrow(v) || v.ccdf[k] != v.ccdf[k+1])]
        lower = min(lower, minimum(v.ccdf[use]))
        lines!(ax, v.degree[use], v.ccdf[use], color=colors[i], linewidth=3.5)
    end
    ylims!(ax, lower * 0.8, 1.15)
    ax.yticks = ([0.0001, 0.001, 0.01, 0.1, 1.0], ["0.0001", "0.001", "0.01", "0.1", "1"])
    letter(f[1, 1, TopLeft()], "A")
    Legend(f[2, 1], [LineElement(color=c, linewidth=4) for c in colors], ["0%", "40%", "80%"],
           title="Sites removed", orientation=:horizontal, framevisible=false, labelsize=21, titlesize=20)

    per = combine(groupby(g, [:dataset, :removal, :group]), :links_lost => mean => :links_lost)
    b = Axis(f[1, 2], xlabel="Sites removed (%)", ylabel="Partners lost per initial species", xticks=0:20:80)
    for (group, color) in [("Generalists", PURPLE), ("Specialists", ORANGE)]
        z = per[per.group .== group, :]
        for ds in DATASETS
            q = sort(z[z.dataset .== ds, :], :removal)
            lines!(b, 100q.removal, q.links_lost, color=(color, 0.18), linewidth=1.3)
        end
        v = sort(combine(groupby(z, :removal), :links_lost => mean => :value), :removal)
        lines!(b, 100v.removal, v.value, color=color, linewidth=4)
        scatter!(b, 100v.removal, v.value, color=color, markersize=16)
    end
    xlims!(b, -2, 82); ylims!(b, 0, nothing)
    letter(f[1, 2, TopLeft()], "B")
    Legend(f[2, 2], [MarkerElement(color=PURPLE, marker=:circle, markersize=18), MarkerElement(color=ORANGE, marker=:circle, markersize=18)],
           ["Initially generalist", "Initially specialist"], orientation=:vertical, framevisible=false, labelsize=21)

    # C: still-connected species, specialist/generalist re-drawn on the remaining network
    levels = [0.0, 0.4, 0.8]
    parts = [(:specialist_to_specialist, ORANGE, false, "Specialist → specialist"),
             (:generalist_to_specialist, PURPLE, true, "Generalist → specialist"),
             (:specialist_to_generalist, ORANGE, true, "Specialist → generalist"),
             (:generalist_to_generalist, PURPLE, false, "Generalist → generalist")]
    c = Axis(f[1, 3], xlabel="Sites removed (%)", ylabel="Connected species (%)", xticks=(1:3, ["0", "40", "80"]), yticks=0:20:100)
    for (i, r) in enumerate(levels)
        z = comp[comp.removal .== r, :]; base = 0.0
        for (field, color, hatched, _) in parts
            v = 100nanmean(z[!, field])
            fill = hatched ? Makie.LinePattern(direction=Vec2f(1, 1), width=1.5, tilesize=(12, 12),
                                               linecolor=color, backgroundcolor=(color, 0.35)) : color
            poly!(c, Rect2f(i - 0.3, base, 0.6, v), color=fill, strokecolor=hatched ? color : :white, strokewidth=1)
            base += v
        end
        @assert isapprox(base, 100; atol=1e-6)
        share = 100nanmean(z.specialist_share)
        lines!(c, [i - 0.34, i + 0.34], [share, share], color=:black, linewidth=2.4)
        text!(c, i, share / 2; text=@sprintf("%.0f%%", share), align=(:center, :center), color=:white, fontsize=20)
    end
    xlims!(c, 0.45, 3.55); ylims!(c, 0, 100)
    letter(f[1, 3, TopLeft()], "C")
    Legend(f[2, 3], [PolyElement(color=hatched ? Makie.LinePattern(direction=Vec2f(1, 1), width=1.5, tilesize=(8, 8),
                                                                     linecolor=color, backgroundcolor=(color, 0.35)) : color,
                                 strokecolor=hatched ? color : :white, strokewidth=1) for (_, color, hatched, _) in parts],
           last.(parts), nbanks=2, orientation=:horizontal, framevisible=false, labelsize=18, colgap=12)
    colsize!(f.layout, 1, Relative(0.36)); colsize!(f.layout, 2, Relative(0.27))
    savefig(f, "Figure4")
end

function figureS1()
    p = load_result("species", "support_vs_degree"; types=Dict(:species => String))
    f = Figure(size=(1800, 730), figure_padding=(45, 25, 30, 25))
    colsize!(f.layout, 1, Relative(0.28)); colgap!(f.layout, 65)

    a = Axis(f[1, 1], xlabel="Regional partners", ylabel="Mean local support per partner",
             xticks=([0, 1], ["Few", "Many"]), yticks=([0, 1], ["Low", "High"]))
    for (y, color) in [([0.2, 0.8], PURPLE), ([0.5, 0.5], :gray50), ([0.8, 0.2], ORANGE)]
        lines!(a, [0, 1], y, color=color, linewidth=4)
    end
    xlims!(a, -0.05, 1.05); ylims!(a, 0, 1)
    letter(f[1, 1, TopLeft()], "A")
    Legend(f[2, 1], [LineElement(color=c, linewidth=4) for c in [PURPLE, :gray50, ORANGE]],
           ["Higher in generalists", "Equal support", "Higher in specialists"], framevisible=false, labelsize=19)

    facets = GridLayout(f[1, 2]); colgap!(facets, 23); rowgap!(facets, 25)
    for (i, ds) in enumerate(DATASETS)
        v = p[p.dataset .== ds, :]
        ax = Axis(facets[cld(i, 5), mod1(i, 5)], title=label(ds), titlesize=17, xticklabelsize=15, yticklabelsize=15,
                  xticks=WilkinsonTicks(3), yticks=WilkinsonTicks(3))
        for (guild, marker, color) in [("consumer", :circle, PURPLE), ("resource", :rect, GREEN)]
            z = v[v.guild .== guild, :]
            scatter!(ax, z.degree, z.mean_support, color=(color, 0.7), marker=marker, markersize=9)
            x = Float64.(z.degree); y = z.mean_support
            slope = sum((x .- mean(x)) .* (y .- mean(y))) / sum((x .- mean(x)) .^ 2)
            intercept = mean(y) - slope * mean(x)
            xx = [minimum(x), maximum(x)]
            lines!(ax, xx, intercept .+ slope .* xx, color=color, linewidth=2.7)
        end
    end
    Label(facets[3, 1:5], "Regional partners", fontsize=23)
    Label(facets[1:2, 0], "Mean local support per partner", rotation=pi / 2, fontsize=23)
    letter(f[1, 2, TopLeft()], "B")
    Legend(f[2, 2], [MarkerElement(color=PURPLE, marker=:circle, markersize=18), MarkerElement(color=GREEN, marker=:rect, markersize=18)],
           ["Consumers", "Resources"], orientation=:horizontal, framevisible=false, labelsize=21)
    savefig(f, "FigureS1")
end

const FAMILIES = ["Power law", "Truncated power law", "Log-normal", "Exponential"]

function figureS2()
    props = load_result("degree", "summary_proportions")
    colors = [BLUE, "#AA4499", GREEN, ORANGE]
    f = Figure(size=(850, 700), figure_padding=(30, 25, 25, 20))
    ax = Axis(f[1, 1], xlabel="Sites removed (%)", ylabel="Datasets (%)", xticks=(1:3, ["0", "40", "80"]), yticks=0:20:100)
    for (i, r) in enumerate([0.0, 0.4, 0.8])
        base = 0.0
        for (j, name) in enumerate(FAMILIES)
            v = only(props.percentage[(props.removal .== r) .& (props.model .== name)])
            if v > 0
                poly!(ax, Rect2f(i - 0.32, base, 0.64, v), color=colors[j])
                text!(ax, i, base + v / 2; text="$(Int(v))%", align=(:center, :center), color=:white, fontsize=24)
            end
            base += v
        end
        @assert base == 100
    end
    xlims!(ax, 0.4, 3.6); ylims!(ax, 0, 100)
    Legend(f[2, 1], [PolyElement(color=c) for c in colors], FAMILIES, orientation=:horizontal, nbanks=2, framevisible=false, labelsize=21)
    savefig(f, "FigureS2")
end

function tables()
    sel = load_result("degree", "selected")
    fits = load_result("degree", "fits")
    with_theme(Theme(font="Arial")) do
        # Selected family, median parameters and KS fit
        t = Figure(size=(1600, 1500))
        Label(t[1, 1], "Community", font=:bold, fontsize=21)
        for (j, f) in enumerate([0.0, 0.4, 0.8])
            Label(t[1, j+1], f == 0 ? "0% (Baseline)" : "$(Int(100f))% Removal\n(medians; 100 removals)", font=:bold, fontsize=18)
        end
        for (i, ds) in enumerate(DATASETS)
            Label(t[i+1, 1], "C$i\n" * label(ds), fontsize=18, halign=:left)
            for (j, f) in enumerate([0.0, 0.4, 0.8])
                r = only(eachrow(sel[(sel.dataset .== ds) .& (sel.removal .== f), :]))
                Label(t[i+1, j+1], r.best_model * "\nParam: " * r.parameters * @sprintf("\nKS D: %.3f\nKS p: %.3f", r.KS_D, r.KS_p), fontsize=17)
            end
        end
        rowgap!(t.layout, 16); colgap!(t.layout, 32); resize_to_layout!(t)
        save(joinpath(OUT, "TableS_reference.png"), t; px_per_unit=2)

        # AIC of every family; winner = highest mean AIC weight
        labels = ["Power law", "Truncated\npower law", "Log-normal", "Exponential"]
        fractions = [0.0, 0.4, 0.8]
        s = combine(groupby(fits[in.(fits.removal, Ref(fractions)), :], [:dataset, :removal, :model]),
                    :AIC => mean => :AIC, :AIC_weight => mean => :weight, nrow => :sequences)
        s.winner = [isapprox(r.weight, maximum(s.weight[(s.dataset .== r.dataset) .& (s.removal .== r.removal)]); atol=1e-10, rtol=0)
                    for r in eachrow(s)]
        @assert all(s.sequences .== ifelse.(s.removal .== 0, 1, 100))
        winner, normal = "#0072B2", "#303030"
        a = Figure(size=(1900, 750), fontsize=17)
        Label(a[0, 1:13], "AIC by model and removal level", font=:bold, fontsize=24)
        Label(a[1:2, 1], "Community", font=:bold, fontsize=19, halign=:left)
        for (j, f) in enumerate(fractions)
            cols = (2+4*(j-1)):(5+4*(j-1))
            Label(a[1, cols], "$(Int(100f))% removal", font=:bold, fontsize=21)
            for mi in 1:4; Label(a[2, cols[mi]], labels[mi], fontsize=16); end
        end
        for (i, ds) in enumerate(DATASETS)
            Label(a[i+2, 1], "C$i  " * label(ds), fontsize=17, halign=:left)
            for (j, f) in enumerate(fractions), mi in 1:4
                r = only(eachrow(s[(s.dataset .== ds) .& (s.removal .== f) .& (s.model .== FAMILIES[mi]), :]))
                Label(a[i+2, 1+4*(j-1)+mi], @sprintf("%.3f", r.AIC) * (r.winner ? " ★" : ""), fontsize=17,
                      font=r.winner ? :bold : :regular, color=r.winner ? winner : normal)
            end
        end
        Label(a[13, 1:13], "★ Winner: highest mean AIC weight. 0%: baseline AIC. 40% and 80%: mean AIC across 100 removals.",
              fontsize=16, color=winner)
        colgap!(a.layout, 18); rowgap!(a.layout, 16); resize_to_layout!(a)
        save(joinpath(OUT, "TableS_AIC.png"), a; px_per_unit=2)
    end
end

const ALL = [("figure1", figure1), ("figure2", figure2), ("figure3", figure3), ("figure4", figure4),
             ("figures1", figureS1), ("figures2", figureS2), ("tables", tables)]
for (name, draw) in ALL
    (isempty(ARGS) || name in lowercase.(ARGS)) && (draw(); println(name, " saved"))
end
