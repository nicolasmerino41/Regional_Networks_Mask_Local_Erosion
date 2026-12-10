# Networks built from the standardised tables, and the quantities derived from them.
#
# Notation (as in the article):
#   N  number of sites            n  co-occurrence sites of a pair
#   K  local interaction support: number of sites where a regional link was recorded
#   L  number of regional links   M  total local support, ΣK
#   m  number of sites removed

using Statistics

"""
    load_network(ds) -> NamedTuple

Records of dataset `ds` used by the analyses (uncertain occurrences excluded):
`occurrences`, `interactions`, `cooccurrences` (every consumer–resource pair sharing a site),
`sites` (sorted), `N`, and `pairs`: one row per co-occurring pair with columns
dataset, consumer, resource, N, n, K, realised.
"""
function load_network(ds; occurrences=read_table("occurrences"), interactions=read_table("interactions"))
    occ = occurrences[(occurrences.dataset .== ds) .& .!occurrences.uncertain, [:site, :species, :guild]]
    ints = interactions[interactions.dataset .== ds, [:site, :consumer, :resource]]
    co = DataFrame(site=String[], consumer=String[], resource=String[])
    for g in groupby(occ, :site)
        for c in g.species[g.guild .== "consumer"], r in g.species[g.guild .== "resource"]
            push!(co, (g.site[1], c, r))
        end
    end
    sort!(unique!(co), [:site, :consumer, :resource])
    sites = sort(unique(occ.site)); N = length(sites)
    n = combine(groupby(co, [:consumer, :resource]), nrow => :n)
    k = combine(groupby(ints, [:consumer, :resource]), nrow => :K)
    p = leftjoin(n, k; on=[:consumer, :resource]); p.K = Int.(coalesce.(p.K, 0))
    sort!(p, [:consumer, :resource])   # fixed order: the null model draws links in this order
    p.dataset = fill(ds, nrow(p)); p.N = fill(N, nrow(p)); p.realised = p.K .> 0
    @assert all(0 .<= p.K .<= p.n .<= N)
    (occurrences=occ, interactions=ints, cooccurrences=co, sites=sites, N=N,
     pairs=select(p, :dataset, :consumer, :resource, :N, :n, :K, :realised))
end

"""Supporting sites of each regional link (rows of `links`), as site indices into `sites`."""
function link_supports(links, ints, sites)
    si = Dict(s => i for (i, s) in enumerate(sites))
    li = Dict((r.consumer, r.resource) => i for (i, r) in enumerate(eachrow(links)))
    supports = [Int[] for _ in 1:nrow(links)]
    for r in eachrow(ints)
        push!(supports[li[(r.consumer, r.resource)]], si[r.site])
    end
    foreach(unique!, supports)
    supports
end

# ----------------------------------------------------------------------------
# Random site removal: exact expectations
# ----------------------------------------------------------------------------

"""
Probability that something recorded at `k` of `N` sites is still recorded somewhere after
`m` sites are removed uniformly at random: 1 − C(m,k)/C(N,k).
"""
survive(N, m, k) = m < k ? 1.0 : 1 - prod((m - j) / (N - j) for j in 0:k-1)

"""Removal levels used for gap averages: m = 0, 1, …, ⌊0.8N⌋."""
gap_levels(N) = 0:fld(4N, 5)

"""
Regional–local gap (percentage points): share of regional links retained minus share of
local support retained (1 − m/N), averaged over `gap_levels(N)`.
"""
mean_gap(K, N) = 100mean(mean(survive(N, m, k) for k in K) - (1 - m / N) for m in gap_levels(N))

"""Gap contribution of a link with support k: mean over gap levels of survive − (1 − m/N)."""
gap_coefficients(N) = [mean(survive(N, m, k) - (1 - m / N) for m in gap_levels(N)) for k in 1:N]

skewness(x) = mean((x .- mean(x)) .^ 3) / mean((x .- mean(x)) .^ 2)^1.5

# ----------------------------------------------------------------------------
# Specialists and generalists
# ----------------------------------------------------------------------------

"""
Degree cut-off separating specialists from generalists: sort the distinct degree values and
take the lower middle one. Species with degree ≤ cut-off are specialists.
"""
specialist_cutoff(degree) = (vals = sort(unique(degree)); vals[max(1, fld(length(vals), 2))])

# ----------------------------------------------------------------------------
# Inequality of local support among regional links
# ----------------------------------------------------------------------------

"""Lorenz curve of support: cumulative link fraction x and support share y, links sorted by K."""
function lorenz(K)
    k = sort(K); L = length(k)
    vcat(0.0, collect(1:L) ./ L), vcat(0.0, cumsum(k) ./ sum(k))
end

"""Gini coefficient of K (one minus twice the area under the Lorenz curve)."""
function gini(K)
    x, y = lorenz(K)
    1 - sum(diff(x) .* (y[1:end-1] .+ y[2:end]))
end

"""Share of total support M held by the best-supported 10% of links (boundary link interpolated)."""
function top10_share(K)
    x, y = lorenz(K); L = length(K)
    pos = 0.9L; i = floor(Int, pos)
    bottom = i == L ? 1.0 : y[i+1] + (pos - i) * (y[i+2] - y[i+1])
    1 - bottom
end
