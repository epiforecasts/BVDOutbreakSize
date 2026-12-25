## Tests for `safe_nbinomial`, the guarded NegativeBinomial used by the
## surveillance streams' draws, and `SafeNegBinomial`, their density. A bad
## dispersion or mean must not throw: a draw is still made, and the density is
## `NaN`.

@testitem "safe_nbinomial: zero/negative/non-finite dispersion is valid" begin
    using BVDOutbreakSize: safe_nbinomial
    using Distributions: NegativeBinomial, params, succprob, mean

    ## An unguarded k = 0 would throw `DomainError: r > 0`.
    for k in (0.0, -1.0, -eps(), NaN, Inf)
        d = safe_nbinomial(k, 5.0)
        @test d isa NegativeBinomial
        @test params(d)[1] > 0          # r floored strictly positive
        @test 0 < succprob(d) < 1
        @test isfinite(mean(d))
    end
end

@testitem "safe_nbinomial: valid dispersion passes through" begin
    using BVDOutbreakSize: safe_nbinomial
    using Distributions: NegativeBinomial, params, mean

    ## A normal dispersion is used as-is, and the mean matches the requested
    ## μ (the NegativeBinomial mean is r(1-p)/p with p = r/(r+μ)).
    d = safe_nbinomial(2.0, 10.0)
    @test params(d)[1] == 2.0
    @test mean(d) ≈ 10.0 rtol = 1.0e-6
end

@testitem "safe_nbinomial: zero mean is handled" begin
    using BVDOutbreakSize: safe_nbinomial
    using Distributions: succprob

    d = safe_nbinomial(3.0, 0.0)
    @test 0 < succprob(d) < 1
end

@testitem "negative binomial logpdf holds at a floored mean" begin
    using BVDOutbreakSize: SafeNegBinomial, NegBinomialVector
    using Distributions: NegativeBinomial, logpdf
    using SpecialFunctions: loggamma

    ## The log density from its formula, in extended precision.
    function exact(k, m, x)
        k, m = big(k), big(m)
        return loggamma(k + x) - loggamma(k) - loggamma(big(x) + 1) +
            k * log(k / (k + m)) + x * log(m / (k + m))
    end
    for k in (0.2, 0.6, 1.1, 2.17, 8.3), x in (0, 3, 100)
        @test logpdf(SafeNegBinomial(k, 0.0), x) ≈ exact(k, eps(), x)
    end
    @test logpdf(NegBinomialVector(0.6, [0.0, 4.0]), [100, 7]) ≈
        exact(0.6, eps(), 100) + exact(0.6, 4.0, 7)
    ## Away from the floor it is the `NegativeBinomial` density.
    for k in (0.3, 6.5, 400.0), m in (0.2, 12.0, 900.0), x in (0, 5, 800)
        @test logpdf(SafeNegBinomial(k, m), x) ≈
            logpdf(NegativeBinomial(k, k / (k + m)), x)
    end
    @test logpdf(SafeNegBinomial(2.0, 3.0), -1) == -Inf
    @test logpdf(SafeNegBinomial(2.0, 3.0), 1.5) == -Inf
end

@testitem "summed NegativeBinomial likelihoods match one term per count" begin
    using BVDOutbreakSize: safe_nbinomial, safe_rate,
        vintage_increments_model, censored_occupancy_model, NegBinomialVector
    using Distributions: logpdf, censored
    using Random: Xoshiro
    using Turing: DynamicPPL
    using Turing.DynamicPPL: @varname

    loglik(m) = DynamicPPL.loglikelihood(m, DynamicPPL.VarInfo(Xoshiro(1), m))
    μ = [12.0, 0.0, 40.5, 7.2, 90.0]
    x = [10, 0, 44, 3, 60]
    k = 6.5

    ## A fully observed vector is one summed term, equal to a `~` per count.
    per_term = sum(logpdf(safe_nbinomial(k, safe_rate(μ[i])), x[i]) for i in 1:5)
    @test loglik(vintage_increments_model(μ, x, k)) ≈ per_term
    @test loglik(vintage_increments_model(Float64[], Int[], k)) == 0

    ## Counts at the ceiling score the censored tail, the rest the pmf.
    ceilings = [1.0e6, 1.0e6, 44.0, 1.0e6, 60.0]
    per_term_c = sum(
        logpdf(
            censored(
                safe_nbinomial(k, safe_rate(μ[i]));
                upper = safe_rate(ceilings[i])
            ), x[i]
        ) for i in 1:5
    )
    @test loglik(censored_occupancy_model(μ, ceilings, x, k)) ≈ per_term_c

    ## A `missing` vector samples as one variable under the whole-vector
    ## key the predictive path reads, with each entry drawn from its own
    ## kernel. A draw above a ceiling returns the ceiling.
    keyset(m) = Set(keys(DynamicPPL.VarInfo(Xoshiro(1), m)))
    @test keyset(vintage_increments_model(μ, missing, k)) ==
        Set([@varname(increments)])
    @test keyset(censored_occupancy_model(μ, ceilings, missing, k)) ==
        Set([@varname(obs)])
    draw = vintage_increments_model(μ, missing, k)(Xoshiro(2)).increments
    @test draw isa Vector{Int} && length(draw) == 5 && all(>=(0), draw)
    low = [100.0, 100.0, 5.0]
    frac = [44.5, 60.0, 1.0e6]
    draw = censored_occupancy_model(low, frac, missing, k)(Xoshiro(2)).obs
    @test draw isa Vector{Float64} && all(draw .<= frac)
    ## The censored vector draws what a `censored` NegativeBinomial per entry
    ## draws from the same stream.
    entries = [
        censored(safe_nbinomial(k, safe_rate(low[i])); upper = frac[i])
            for i in 1:3
    ]
    rng = Xoshiro(3)
    @test rand(Xoshiro(3), censored(NegBinomialVector(k, low); upper = frac)) ==
        [rand(rng, e) for e in entries]
    ## No vintages: no variable.
    @test isempty(keyset(vintage_increments_model(Float64[], missing, k)))
    @test isempty(keyset(censored_occupancy_model(Float64[], Float64[], missing, k)))
end

@testitem "nbinomial_logtail matches the censored logpdf at the ceiling" begin
    using BVDOutbreakSize: nbinomial_logtail, NegBinomialVector
    using Distributions: NegativeBinomial, logpdf, censored

    ## The reference is Distributions' `censored` logpdf, which takes the tail
    ## from Rmath. The grid includes tails too small for a normal float.
    for r in (0.3, 2.0, 8.3, 200.0), μ in (5.0, 40.0, 400.0), u in (1, 40, 300)
        d = NegativeBinomial(r, r / (r + μ))
        @test nbinomial_logtail(d, u) ≈
            logpdf(censored(d; upper = float(u)), u) rtol = 1.0e-10
    end
    d = NegativeBinomial(8.3, 0.2)
    @test nbinomial_logtail(d, 0) == 0
    @test nbinomial_logtail(d, 44.5) ≈
        logpdf(censored(d; upper = 44.5), 44.5) rtol = 1.0e-10
    ## A count above its ceiling has no probability.
    @test logpdf(
        censored(NegBinomialVector(8.3, [30.0]); upper = [40.0]), [41]
    ) == -Inf
end

@testitem "a mean or dispersion out of range gives a NaN density" begin
    using BVDOutbreakSize: safe_rate, SafePoisson, SafeNegBinomial,
        NegBinomialVector, lognormal_meansd, discretise_censored
    using Distributions: logpdf, censored, NegativeBinomial

    ## Only a zero is floored.
    @test safe_rate(0.0) == safe_rate(1.0e-20) == eps()
    @test safe_rate(3.5) == 3.5
    @test safe_rate(0.0f0) === eps(Float32)
    for μ in (-1.0, -1.0e-12, NaN, Inf, -Inf)
        @test isnan(safe_rate(μ))
        for x in (0, 3)
            @test isnan(logpdf(SafePoisson(safe_rate(μ)), x))
            @test isnan(logpdf(SafeNegBinomial(5.0, μ), x))
            counts = NegBinomialVector(5.0, [10.0, μ])
            @test isnan(logpdf(counts, [8, x]))
            ## At and below the ceiling of a censored count.
            for upper in (3.0, 100.0)
                bounded = censored(counts; upper = [100.0, upper])
                @test isnan(logpdf(bounded, [8, x]))
            end
        end
    end
    ## A dispersion does the same.
    for k in (-1.0, NaN, Inf, -Inf), x in (0, 3)
        counts = NegBinomialVector(k, [10.0, 4.0])
        @test isnan(logpdf(SafeNegBinomial(k, 4.0), x))
        @test isnan(logpdf(counts, [8, x]))
        ## With both counts at their ceilings, and with neither.
        for upper in ([8.0, x], [100.0, 100.0])
            @test isnan(logpdf(censored(counts; upper), [8, x]))
        end
    end
    @test isfinite(logpdf(SafeNegBinomial(0.0, 4.0), 3))
    @test isfinite(logpdf(SafePoisson(safe_rate(0.0)), 3))
    @test isfinite(logpdf(SafeNegBinomial(5.0, 0.0), 3))
    ## A delay built on one has `NaN` weights rather than throwing.
    @test all(isnan, discretise_censored(lognormal_meansd(NaN, 1.0), 10))
end

@testitem "the sampler rejects a proposal with a NaN density" begin
    using BVDOutbreakSize: NegBinomialVector, SafePoisson, safe_rate,
        BetaBinomialVector, StudentTVector, discretise_censored,
        lognormal_meansd, default_adtype
    using Distributions: Normal, logpdf
    using Random: Xoshiro
    using Turing: @model, @addlogprob!, NUTS, sample
    import FlexiChains

    ## `z` is infinite over the upper third of the prior, so the sampler meets
    ## it often. No draw may come from there.
    @model function overflowing(loglik)
        θ ~ Normal(0, 1)
        @addlogprob! loglik(θ > 0.5 ? oftype(θ, Inf) : zero(θ))
    end
    counts(z) = logpdf(NegBinomialVector(5.0, [3 + z, 4 + z]), [4, 3]) +
        logpdf(SafePoisson(safe_rate(2 + z)), 2)
    dispersions(z) = logpdf(NegBinomialVector(5 + z, [3.0, 4.0]), [4, 3])
    shares(z) =
        logpdf(BetaBinomialVector([9, 9], [0.3 + z, 0.4], 0.05), [3, 4])
    scales(z) = logpdf(StudentTVector([1.0, 2.0], [1 + z, 1 + z], 4.0), [2, 2])
    delays(z) = log(discretise_censored(lognormal_meansd(5 + z, 2.0), 10)[4])
    cases = (counts, dispersions, shares, scales, delays)
    @testset "$loglik" for loglik in cases
        chain = sample(
            Xoshiro(1), overflowing(loglik),
            NUTS(200, 0.8; adtype = default_adtype()), 300; progress = false
        )
        θ = vec(collect(chain[:θ]))
        ## The sampler records each proposal it met there as a numerical
        ## error.
        @test any(chain[FlexiChains.Extra(:numerical_error)])
        @test length(θ) == 300
        @test all(<=(0.5), θ)
        ## The rest of the prior is still explored.
        @test minimum(θ) < -1
    end
end
