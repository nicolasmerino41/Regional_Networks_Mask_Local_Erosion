# Consumer degree distributions under random site removal (Fig. 4A, Fig. S2).
#
#   julia --project=. analysis/07_degree_distributions.jl
#
# Degree distributions of consumers with at least one remaining link, at 0, 40 and 80% of sites
# removed, using the 100 removal orders from 05_removal_orders.jl. Four families are fitted by
# maximum likelihood on 1..U, U = number of resource species (src/degree_families.jl), and
# compared by AIC weights. The selected family is the one with the highest AIC weight (0%) or
# highest mean AIC weight across removal replicates (40%, 80%). Fit of the selected family is
# checked with the Kolmogorov–Smirnov D and a parametric bootstrap (199 replicates).
#
# Outputs in results/degree/:
#   ccdf_garraf_pp2.csv  P(degree ≥ k) per replicate, Garraf PP2 consumers and resources (Fig. 4A)
#   fits.csv             every fit: log-likelihood, AIC, AIC weight, KS, parameters
#   model_weights.csv    mean AIC weight per family, dataset and removal level
#   selected.csv         selected family per dataset and removal level, with KS bootstrap p-values
#   summary_proportions.csv  percentage of datasets selecting each family (Fig. S2)

include(joinpath(@__DIR__, "..", "src", "RegionalNetworks.jl"))
using .RegionalNetworks, CSV, DataFrames, Statistics, Random, Printf

const MODELS = ["Power_law", "Cutoff_power_law", "Discrete_lognormal", "Exponential"]
const NAMES = ["Power law", "Truncated power law", "Log-normal", "Exponential"]
const LEVELS = [0.0, 0.4, 0.8]
const BOOTSTRAP = 199
const BOOTSTRAP_SEED = 20261029

pairs = load_result("networks", "pairs"; types=Dict(:consumer => String, :resource => String))
orders = load_result("removal", "removal_orders"; types=Dict(:site => String))
occurrences = read_table("occurrences"); interactions = read_table("interactions")

function parameter_text(model, fs)
    if model == "Power_law"
        @sprintf("α = %.2f", median(z.alpha for z in fs))
    elseif model == "Cutoff_power_law"
        @sprintf("α = %.2f, λ = %.3f", median(z.alpha for z in fs), median(z.lambda for z in fs))
    elseif model == "Exponential"
        @sprintf("λ = %.3f", median(z.lambda for z in fs))
    elseif count(z -> z.boundary, fs) > length(fs) / 2
        "Power-law boundary (σ → ∞)"
    else
        finite = filter(z -> !z.boundary, fs)
        @sprintf("μ = %.2f, σ = %.2f", median(z.mu for z in finite), median(z.sigma for z in finite))
    end
end

"""Remaining degree of each species (index in `ids`) given which links are kept."""
function remaining_degree(ids, keep, S)
    d = zeros(Int, S)
    for j in eachindex(ids)
        d[ids[j]] += keep[j]
    end
    d
end

bootrng = MersenneTwister(BOOTSTRAP_SEED)
ccdf = NamedTuple[]; details = NamedTuple[]; selected = NamedTuple[]; scores = NamedTuple[]
for (di, ds) in enumerate(DATASETS)
    p = pairs[(pairs.dataset .== ds) .& (pairs.K .> 0), :]
    net = load_network(ds; occurrences, interactions)
    N = net.N; L = nrow(p); sites = net.sites
    si = Dict(s => i for (i, s) in enumerate(sites))
    supports = link_supports(p, net.interactions, sites)
    U = length(unique(p.resource))

    # site-by-link incidence and the kept links after removing m sites in replicate b
    rank = Dict(b => begin
        ord = sort(orders[(orders.dataset .== ds) .& (orders.replicate .== b), :], :rank)
        r = zeros(Int, N); for (i, s) in enumerate(ord.site); r[si[s]] = i; end; r
    end for b in 1:100)
    kept(b, m) = [maximum(rank[b][s]) > m for s in supports]

    # Fig. 4A: Garraf PP2 complementary cumulative degree distributions
    if ds == "Garraf_PP2"
        for guild in [:consumer, :resource]
            names = unique(p[!, guild]); ni = Dict(s => i for (i, s) in enumerate(names))
            ids = [ni[s] for s in p[!, guild]]; initial = remaining_degree(ids, trues(L), length(names))
            for b in 1:100, f in LEVELS
                d = remaining_degree(ids, kept(b, round(Int, N * f)), length(names)); d = d[d .> 0]
                for k in 1:maximum(initial)
                    push!(ccdf, (dataset=ds, guild=String(guild), replicate=b, removal=f, degree=k, ccdf=mean(d .>= k)))
                end
            end
        end
    end

    # Fig. S2: family selection for consumer degree
    consumers = sort(unique(p.consumer)); ci = Dict(s => i for (i, s) in enumerate(consumers))
    ids = [ci[s] for s in p.consumer]
    initial = remaining_degree(ids, trues(L), length(consumers)); initial = initial[initial .> 0]
    sequences = Dict(0.0 => [initial], 0.4 => Vector{Int}[], 0.8 => Vector{Int}[])
    for b in 1:100, f in [0.4, 0.8]
        d = remaining_degree(ids, kept(b, round(Int, f * N)), length(consumers)); d = d[d .> 0]
        @assert !isempty(d) && maximum(d) <= maximum(initial)
        push!(sequences[f], d)
    end
    for f in LEVELS
        seqs = sequences[f]; counts = [[count(==(k), d) for k in 1:U] for d in seqs]
        fitted = [[fit(c, m) for m in MODELS] for c in counts]
        weights = [(a = [z.aic for z in fs]; w = exp.(-0.5 .* (a .- minimum(a))); w ./ sum(w)) for fs in fitted]
        avgweights = [mean(w[mi] for w in weights) for mi in eachindex(MODELS)]
        winner = argmax(avgweights); ordered = sort(avgweights; rev=true)
        fs = [z[winner] for z in fitted]
        boots = [bootstrap(counts[i], MODELS[winner], fs[i], bootrng, BOOTSTRAP) for i in eachindex(counts)]
        ps = [z.p for z in boots]
        @assert maximum(z.kkt for z in fs) < 1e-6
        for (b, allfits) in enumerate(fitted), (mi, z) in enumerate(allfits)
            push!(details, (dataset=ds, removal=f, actual_removal=round(Int, f * N) / N, replicate=b,
                n=sum(counts[b]), upper_degree=U, model=NAMES[mi], log_likelihood=z.ll, AIC=z.aic,
                AIC_weight=weights[b][mi], KS_D=z.D, KS_p=mi == winner ? ps[b] : NaN,
                alpha=z.alpha, lambda=z.lambda, mu=z.mu, sigma=z.sigma, boundary=z.boundary, kkt=z.kkt))
        end
        for mi in eachindex(MODELS)
            push!(scores, (dataset=ds, removal=f, model=NAMES[mi], mean_AIC_weight=avgweights[mi],
                           replicate_win_fraction=mean(argmax(w) == mi for w in weights)))
        end
        push!(selected, (dataset=ds, removal=f, actual_removal=round(Int, f * N) / N, best_model=NAMES[winner],
            parameters=parameter_text(MODELS[winner], fs), KS_D=median(z.D for z in fs), KS_p=median(ps),
            KS_p_low=minimum(ps), KS_p_high=maximum(ps), fraction_p_below_005=mean(ps .< 0.05),
            mean_AIC_weight=avgweights[winner], runner_up_weight=ordered[2],
            replicate_win_fraction=mean(argmax(w) == winner for w in weights),
            boundary_fraction=mean(z.boundary for z in fs), sequences=length(seqs)))
        println(ds, " ", Int(100f), "%: ", NAMES[winner], "; weight=", round(avgweights[winner]; digits=2)); flush(stdout)
    end
end

sel = DataFrame(selected)
proportions = DataFrame([(removal=f, model=NAMES[mi], datasets=count((sel.removal .== f) .& (sel.best_model .== NAMES[mi])),
                          percentage=10count((sel.removal .== f) .& (sel.best_model .== NAMES[mi])))
                         for f in LEVELS for mi in eachindex(MODELS)])
save_result("degree", "ccdf_garraf_pp2", DataFrame(ccdf))
save_result("degree", "fits", DataFrame(details))
save_result("degree", "model_weights", DataFrame(scores))
save_result("degree", "selected", sel)
save_result("degree", "summary_proportions", proportions)
