# Species-level analyses (Fig. S1, Fig. 4B–C).
#
#   julia --project=. analysis/06_species_level.jl
#
# Specialists and generalists: within each dataset and guild, sort the distinct values of
# regional degree; species whose degree is at or below the lower middle value are specialists,
# the rest generalists (group sizes differ).
#
# Outputs in results/species/:
#   support_vs_degree.csv  each species: regional degree and mean K over its links (Fig. S1B)
#   ols_fits.csv           ordinary least squares of mean K on degree, by dataset and guild
#   group_definitions.csv  degree cut-off and group sizes, by dataset and guild
#   groups.csv             partners lost and share still connected, per removal replicate,
#                          at 0, 20, 40, 60 and 80% of sites removed (Fig. 4B)
#   composition.csv        connected species re-classified with the same rule on their remaining
#                          degree, compared with their initial group (Fig. 4C); averaged over
#                          replicates, by dataset and guild

include(joinpath(@__DIR__, "..", "src", "RegionalNetworks.jl"))
using .RegionalNetworks, CSV, DataFrames, Statistics

const LEVELS = [0.0, 0.2, 0.4, 0.6, 0.8]
nanmean(x) = (y = filter(!isnan, x); isempty(y) ? NaN : mean(y))

pairs = load_result("networks", "pairs"; types=Dict(:consumer => String, :resource => String))
orders = load_result("removal", "removal_orders"; types=Dict(:site => String))
occurrences = read_table("occurrences"); interactions = read_table("interactions")

points = NamedTuple[]; fits = NamedTuple[]; definitions = NamedTuple[]
groups = NamedTuple[]; composition = NamedTuple[]

for ds in DATASETS
    p = pairs[(pairs.dataset .== ds) .& (pairs.K .> 0), :]
    net = load_network(ds; occurrences, interactions)
    N = net.N; L = nrow(p); sites = net.sites
    supports = link_supports(p, net.interactions, sites)
    @assert length.(supports) == p.K
    si = Dict(s => i for (i, s) in enumerate(sites))

    # Fig. S1: regional degree and mean support per partner
    for guild in [:consumer, :resource]
        z = combine(groupby(p, guild), nrow => :degree, :K => mean => :mean_support)
        for r in eachrow(z)
            push!(points, (dataset=ds, guild=String(guild), species=r[guild], degree=r.degree, mean_support=r.mean_support))
        end
        x = Float64.(z.degree); y = z.mean_support
        slope = sum((x .- mean(x)) .* (y .- mean(y))) / sum((x .- mean(x)) .^ 2)
        push!(fits, (dataset=ds, guild=String(guild), intercept=mean(y) - slope * mean(x), slope=slope, n=length(x)))
    end

    # last-removed supporting site of each link, for every removal order
    lastrank = Dict{Int,Vector{Int}}()
    for b in 1:100
        ord = sort(orders[(orders.dataset .== ds) .& (orders.replicate .== b), :], :rank)
        @assert Set(ord.site) == Set(sites)
        rank = zeros(Int, N)
        for (i, s) in enumerate(ord.site)
            rank[si[s]] = i
        end
        lastrank[b] = [maximum(rank[s]) for s in supports]
    end

    for guild in ["consumer", "resource"]
        ids = String.(p[!, Symbol(guild)])
        names = unique(ids); ni = Dict(s => i for (i, s) in enumerate(names))
        endpoints = [ni[s] for s in ids]
        degree = [count(==(s), ids) for s in names]
        cut = specialist_cutoff(degree); general = degree .> cut
        push!(definitions, (dataset=ds, guild=guild, cutoff=cut, specialists=count(.!general), generalists=count(general)))

        for b in 1:100, f in LEVELS
            m = round(Int, N * f)
            ret = zeros(Int, length(names))
            for j in 1:L
                lastrank[b][j] > m && (ret[endpoints[j]] += 1)
            end
            active = ret .> 0
            for (group, mask) in [("Specialists", .!general), ("Generalists", general)]
                push!(groups, (dataset=ds, guild=guild, replicate=b, removal=f, group=group,
                               links_lost=mean(degree[mask] .- ret[mask]),
                               active_fraction=mean(active[mask]),
                               active_count=count(active .& mask), total_active=count(active),
                               generalist_share=count(active .& general) / count(active)))
            end
            # re-classification of the species still connected
            d = ret[active]; was = .!general[active]; now = d .<= specialist_cutoff(d)
            push!(composition, (dataset=ds, guild=guild, replicate=b, removal=f, connected=count(active),
                                specialist_share=mean(now),
                                former_generalists_among_specialists=any(now) ? mean(.!was[now]) : NaN,
                                specialist_to_specialist=mean(was .& now), generalist_to_specialist=mean(.!was .& now),
                                specialist_to_generalist=mean(was .& .!now), generalist_to_generalist=mean(.!was .& .!now)))
        end
    end
    println(ds, " done"); flush(stdout)
end

c = DataFrame(composition)
vals = [:connected, :specialist_share, :former_generalists_among_specialists, :specialist_to_specialist,
        :generalist_to_specialist, :specialist_to_generalist, :generalist_to_generalist]
cg = combine(groupby(c, [:dataset, :guild, :removal]), [v => nanmean => v for v in vals]...)

save_result("species", "support_vs_degree", DataFrame(points))
save_result("species", "ols_fits", DataFrame(fits))
save_result("species", "group_definitions", DataFrame(definitions))
save_result("species", "groups", DataFrame(groups))
save_result("species", "composition", cg)
