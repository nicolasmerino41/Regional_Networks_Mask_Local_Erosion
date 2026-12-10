# Appendix 1: singleton + geometric description of K, fitted per dataset and transferred to
# held-out datasets.
#
#   julia --project=. analysis/appendix1/03_singleton_geometric.jl
#
# Own fit: s and r estimated from the dataset's own support values (src/support_models.jl).
# Transfer: each dataset in turn is held out and given the arithmetic means of s and r over the
# other nine; only its N is used. For both, the expected share of regional links retained is
# compared with the empirical one at m = 0..⌊0.8N⌋, giving gap errors in percentage points.
#
# Outputs in results/appendix1/:
#   singleton_geometric_fits.csv     s, r, log-likelihood per dataset; transferred s, r
#   singleton_geometric_errors.csv   per dataset: MAE, maximum and signed mean gap error, own fit and transfer
#   singleton_geometric_curves.csv   gap error at every removal level, own fit and transfer

include(joinpath(@__DIR__, "..", "..", "src", "RegionalNetworks.jl"))
using .RegionalNetworks, CSV, DataFrames, Statistics

pairs = load_result("networks", "pairs"; types=Dict(:consumer => String, :resource => String))
support = Dict(ds => begin
    p = pairs[(pairs.dataset .== ds) .& (pairs.K .> 0), :]
    (K=Int.(p.K), N=only(unique(p.N)))
end for ds in DATASETS)
fits = Dict(ds => fit_singleton_geometric(support[ds].K, support[ds].N) for ds in DATASETS)

fitrows = NamedTuple[]; errors = NamedTuple[]; curves = NamedTuple[]
for ds in DATASETS
    K, N = support[ds]; f = fits[ds]
    others = [fits[d] for d in DATASETS if d != ds]
    s_t = mean(z.s for z in others); r_t = mean(z.r for z in others)
    push!(fitrows, (dataset=ds, N=N, L=length(K), s=f.s, r=f.r, log_likelihood=f.loglik,
                    transferred_s=s_t, transferred_r=r_t))
    empirical = [mean(K .== k) for k in 1:N]
    own = gap_errors(f.p, empirical, N)
    transferred = gap_errors(singleton_geometric_pmf(s_t, r_t, N), empirical, N)
    for (i, m) in enumerate(gap_levels(N))
        push!(curves, (dataset=ds, N=N, m=m, removal=m / N, own_fit_error=own[i], transferred_error=transferred[i]))
    end
    push!(errors, (dataset=ds, N=N,
        own_fit_mae=mean(abs.(own)), own_fit_max=maximum(abs.(own)), own_fit_signed_mean=mean(own),
        transferred_mae=mean(abs.(transferred)), transferred_max=maximum(abs.(transferred)),
        transferred_signed_mean=mean(transferred),
        transferred_signed_at_max=transferred[argmax(abs.(transferred))]))
end
e = DataFrame(errors)
save_result("appendix1", "singleton_geometric_fits", DataFrame(fitrows))
save_result("appendix1", "singleton_geometric_errors", e)
save_result("appendix1", "singleton_geometric_curves", DataFrame(curves))
show(e[:, [:dataset, :own_fit_mae, :transferred_mae, :transferred_signed_mean, :transferred_max]]; allrows=true); println()
println("mean MAE own fit ", round(mean(e.own_fit_mae); digits=2), " -> transferred ", round(mean(e.transferred_mae); digits=2))
