# Known-link null model (Fig. 3C–D).
#
#   julia --project=. analysis/04_known_link_null.jl
#
# For each dataset, total support M is allocated at random among the L observed regional
# links, each link receiving between 1 and n supporting sites (its co-occurrence sites); every
# such allocation of interaction records to co-occurrence sites is equally likely. 5,000 exact
# draws per dataset (src/known_link_null.jl). For each draw: percentage of singleton links, the
# Gini coefficient of K, the share of M held by the best-supported 10% of links, and the mean
# regional–local gap (as in 02_retention.jl).
#
# Outputs in results/known_link_null/:
#   summary.csv        empirical value, null mean, SD, central 95% interval, difference and
#                      standardised effect size (difference / null SD), per dataset
#   frequencies.csv    empirical and null frequency of each K
#   sampler_check.csv  exhaustive check of the sampler on small cases

include(joinpath(@__DIR__, "..", "src", "RegionalNetworks.jl"))
using .RegionalNetworks, CSV, DataFrames, Statistics, Random

const DRAWS = 5000
const SEED = 731113          # dataset i uses MersenneTwister(SEED + i)

check = sampler_check(); @assert check.passed
save_result("known_link_null", "sampler_check", DataFrame([check]))

pairs = load_result("networks", "pairs"; types=Dict(:consumer => String, :resource => String))
summary = NamedTuple[]; frequencies = NamedTuple[]
for (di, ds) in enumerate(DATASETS)
    p = pairs[(pairs.dataset .== ds) .& (pairs.K .> 0), :]
    N = only(unique(p.N)); K = Int.(p.K); C = Int.(p.n); L = length(K); M = sum(K)
    coeff = gap_coefficients(N)
    D, P = table(C, M)
    rng = MersenneTwister(SEED + di)
    freq = zeros(DRAWS, N); gap = zeros(DRAWS); gi = zeros(DRAWS); top = zeros(DRAWS)
    for b in 1:DRAWS
        sim = draw(rng, C, M, D, P)
        for k in sim
            freq[b, k] += 1 / L
        end
        gi[b] = gini(sim); top[b] = 100top10_share(sim)
        gap[b] = 100sum(freq[b, :] .* coeff)
    end
    singleton = 100freq[:, 1]
    es = 100mean(K .== 1); eg = mean_gap(K, N)
    push!(summary, (dataset=ds, N=N, L=L, M=M,
        empirical_singleton=es, null_singleton=mean(singleton), singleton_sd=std(singleton),
        singleton_lo=quantile(singleton, 0.025), singleton_hi=quantile(singleton, 0.975),
        singleton_difference=es - mean(singleton), singleton_ses=(es - mean(singleton)) / std(singleton),
        empirical_gap=eg, null_gap=mean(gap), gap_sd=std(gap),
        gap_lo=quantile(gap, 0.025), gap_hi=quantile(gap, 0.975),
        gap_difference=eg - mean(gap), gap_ses=(eg - mean(gap)) / std(gap),
        gap_below_interval=eg < quantile(gap, 0.025),
        empirical_gini=gini(K), null_gini=mean(gi), gini_sd=std(gi),
        gini_lo=quantile(gi, 0.025), gini_hi=quantile(gi, 0.975), gini_above_interval=gini(K) > quantile(gi, 0.975),
        empirical_top10=100top10_share(K), null_top10=mean(top), top10_sd=std(top),
        top10_lo=quantile(top, 0.025), top10_hi=quantile(top, 0.975), top10_above_interval=100top10_share(K) > quantile(top, 0.975)))
    for k in 1:N
        push!(frequencies, (dataset=ds, K=k, empirical=mean(K .== k), null_mean=mean(freq[:, k]),
                            null_lo=quantile(freq[:, k], 0.025), null_hi=quantile(freq[:, k], 0.975)))
    end
    println(ds, " done"); flush(stdout)
end
s = DataFrame(summary)
save_result("known_link_null", "summary", s)
save_result("known_link_null", "frequencies", DataFrame(frequencies))
show(s[:, [:dataset, :singleton_difference, :gap_difference, :empirical_gini, :null_gini, :gini_above_interval,
           :empirical_top10, :null_top10, :top10_above_interval]]; allrows=true)
println()
