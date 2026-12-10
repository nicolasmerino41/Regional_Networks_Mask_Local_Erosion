# Exact conditional sampler for the known-link null model.
#
# Allocates total support M among L known links, link i receiving K_i in 1..C_i (its
# co-occurrence sites), with probability proportional to prod_i binom(C_i, K_i): every way of
# placing M interaction records on the co-occurrence sites of known links, each link keeping at
# least one, is equally likely. `table` precomputes partial sums; `draw` samples backwards.

function probabilities(c,p)
    logw=[sum(log((c-j+1)/j) for j in 1:k)+k*log(p)+(c-k)*log1p(-p) for k in 1:c]
    w=exp.(logw.-maximum(logw));w/sum(w)
end
function table(C,M)
    low=1e-8;high=1-1e-8
    for _ in 1:55
        p=(low+high)/2
        if sum(c*p/(-expm1(c*log1p(-p))) for c in C)>M;high=p;else;low=p;end
    end
    P=[probabilities(c,(low+high)/2) for c in C]
    D=zeros(length(C)+1,M+1);D[1,1]=1
    for i in eachindex(C)
        for total in i:min(sum(@view C[1:i]),M),k in 1:min(C[i],total-i+1)
            D[i+1,total+1]+=P[i][k]*D[i,total-k+1]
        end
        D[i+1,:]./=maximum(@view D[i+1,:])
    end
    @assert D[end,M+1]>0
    D,P
end
function draw(rng,C,M,D,P)
    K=zeros(Int,length(C));left=M
    for i in length(C):-1:1
        upto=min(C[i],left-i+1);w=[P[i][k]*D[i,left-k+1] for k in 1:upto]
        mass=sum(w);@assert mass>0
        u=rand(rng)*mass;v=0.;chosen=upto
        for k in 1:upto;v+=w[k];if u<=v;chosen=k;break;end;end
        K[i]=chosen;left-=chosen
    end
    @assert left==0 && sum(K)==M && all(1 .<= K .<= C)
    K
end
"""Exhaustive check of the sampler on small cases: returns the largest probability error."""
function sampler_check()
    tested = 0; err = 0.0
    for C in [[2, 3, 4], [1, 3, 2], [4, 4, 4]], M in length(C):sum(C)
        D, P = table(C, M)
        configurations = [collect(k) for k in Iterators.product((1:c for c in C)...) if sum(k) == M]
        exact = [prod(binomial(c, k) for (c, k) in zip(C, K)) for K in configurations]; exact = exact / sum(exact)
        for (K, truth) in zip(configurations, exact)
            left = M; prob = 1.0
            for i in length(C):-1:1
                w = [P[i][k] * D[i, left-k+1] for k in 1:min(C[i], left - i + 1)]
                prob *= w[K[i]] / sum(w); left -= K[i]
            end
            err = max(err, abs(prob - truth)); tested += 1
        end
    end
    (configurations=tested, maximum_probability_error=err, passed=err < 1e-12)
end
