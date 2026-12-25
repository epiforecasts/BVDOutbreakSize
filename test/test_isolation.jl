## Tests for the isolation/treatment-bed occupancy stream ("Patients en
## isolement"), a prevalence (length-of-stay) stream: the suspect inflow
## (BVD treatment stay plus non-BVD rule-out stay) carried through a
## length-of-stay survival into a daily stock, scored against the modelled
## occupancy on each report day. Exercised through `treatment_only_model`
## and `bvd_joint`.

@testitem "censoring_cap: bound from recorded capacity, never below obs" begin
    using BVDOutbreakSize: censoring_cap

    iso_days = [9, 10, 11]
    iso_obs = [260, 262, 315]
    capacity_history = (; days = [9, 10, 11], counts = [400, 410, 452])
    ## Each day takes its recorded capacity (all above the observed count), so
    ## the bound is the data, fixed, and never below the occupancy.
    cap = censoring_cap(iso_days, iso_obs, capacity_history)
    @test cap == [400.0, 410.0, 452.0]
    @test all(cap .>= iso_obs)

    ## A capacity below the count is floored at the count, so the censored NB
    ## never has zero probability on the observation.
    low_cap = (; days = [9], counts = [200])
    @test censoring_cap([9], [260], low_cap) == [260.0]

    ## No recorded capacity gives a large finite no-op bound (not Inf, which
    ## safe_rate would turn into NaN), so the censoring is inactive.
    nocap = censoring_cap([9], [260], (; days = Int[], counts = Int[]))
    @test only(nocap) > 1.0e5

    ## The predictive generator passes the capacity history days-only (counts
    ## emptied) and the occupancy missing; the guard is on the counts, so this
    ## must not index the empty counts vector and returns the no-op cap.
    daysonly = (; days = [9, 10, 11], counts = Int[])
    @test only(censoring_cap([10], missing, daysonly)) > 1.0e5

    ## Nearest-day fill for a report day without its own capacity entry.
    @test censoring_cap([12], [300], capacity_history) == [452.0]
end

@testitem "two-day reporting gap: increments bin across the missing day" begin
    using BVDOutbreakSize: bin_increments, load_observations
    using Dates: Date, value

    ## A missing report day leaves a hole in the per-vintage day-indices (the
    ## latent daily grid is unbroken; only the observations skip a day). The
    ## vintage after the hole is two grid days on, so its increment bin must
    ## span both the missing day's and the report day's modelled values — a
    ## two-day bin — not assume a one-day step. With `daily[t] = t` the bin
    ## value reveals which grid days it summed.
    daily = Float64.(collect(1:10))
    days = [6, 7, 9]             # day 8 absent (no report); 9 is two days on
    binned = bin_increments(daily, days)
    @test binned[end] == daily[8] + daily[9]  # spans the missing + report day
    @test binned[2] == daily[7]               # the unbroken steps stay one-day
    ## Mass conservation: no grid day is double-counted or dropped across the
    ## hole.
    @test sum(binned) == sum(daily[1:days[end]])

    ## The same gap on the live merged manifest. SitRep 043 (26 June) was not
    ## published, so the histories step 25 June -> 27 June and 26 June is a
    ## latent grid day with no observation mapped to it.
    obs = load_observations()
    ## Only require the manifest to reach past the 26 June hole so the indices
    ## below are on-grid; the exact cut-off advances with each data update, so
    ## it is not pinned here.
    @test obs.cutoff >= Date("2026-06-27")
    ## Grid index of a calendar date: the cut-off is the last grid day, and a
    ## day `k` before it sits at index `n - k` (the latent grid is unbroken).
    idx_of(d) = obs.n - value(obs.cutoff - d)
    i26 = idx_of(Date("2026-06-26"))
    i27 = idx_of(Date("2026-06-27"))
    i25 = idx_of(Date("2026-06-25"))
    @test i27 - i25 == 2               # a genuine two-day jump over the hole
    ## No per-vintage history indexes the missing 26 June grid day.
    for nm in (
            :confirmed_history, :confirmed_deaths_history,
            :isolation_history, :treatment_admissions_history,
            :suspected_daily_history, :recovered_history,
        )
        @test i26 ∉ getfield(obs, nm).days
    end
end

@testitem "bed_capacity_walk: positive capacity path over the grid" tags = [
    :slow,
] begin
    using Turing: sample, Prior, returned
    using Random: Xoshiro
    import FlexiChains
    using BVDOutbreakSize: bed_capacity_walk_model

    ## The walk returns a positive bed-capacity path.
    chn = sample(
        bed_capacity_walk_model(30), Prior(), 100;
        chain_type = FlexiChains.VNChain, progress = false
    )
    ks = string.(collect(keys(chn)))
    @test any(k -> occursin("C0", k), ks)
    C0 = vec(Array(chn[:C0]))
    @test all(C0 .> 0)
    m = bed_capacity_walk_model(30)
    @test all(i -> all(>(0), returned(m, rand(Xoshiro(i), m)).C), 1:100)
end

@testitem "bed_capacity_walk: a growth trend that can fall" begin
    using Turing: fix, returned, @varname
    using Statistics: std
    using Random: Xoshiro
    using BVDOutbreakSize: bed_capacity_walk_model

    ## Prior draws both rise and fall from week to week.
    m = bed_capacity_walk_model(60)
    weekly = [diff(log.(returned(m, rand(Xoshiro(i), m)).C[1:7:end])) for i in 1:200]
    @test any(w -> any(<(0), w), weekly)
    @test any(w -> any(>(0), w), weekly)
    ## The first week's growth keeps the prior of the base growth plus one
    ## step, `N(0, 0.05)` and a step of scale `N⁺(0, 0.05)`, an SD of
    ## `√2 · 0.05`.
    first_week = map(1:4000) do i
        C = returned(m, rand(Xoshiro(i), m)).C
        log(C[8] / C[1])
    end
    @test std(first_week) ≈ sqrt(2) * 0.05 rtol = 0.05
    ## `growth0` is the first week's growth on its own, unit innovations
    ## raise the weekly log growth by `σ_growth` each week after it, and the
    ## forecast carries on at the last fitted growth.
    mh = bed_capacity_walk_model(54; cutoff = 40)
    θ = rand(Xoshiro(1), mh)
    nz = length(θ[@varname(z)])
    fixed = fix(
        mh, Dict(
            @varname(growth0) => 0.1, @varname(σ_growth) => 0.01,
            @varname(z) => ones(nz),
            @varname(z_future) => zeros(length(θ[@varname(z_future)])),
        )
    )
    C = returned(fixed, rand(Xoshiro(2), fixed)).C
    @test log(C[8] / C[1]) ≈ 0.1
    @test log(C[15] / C[8]) ≈ 0.11
    @test log(C[29] / C[22]) ≈ 0.13
    @test log(C[54] / C[47]) ≈ 0.1 + 0.01 * nz
end

@testitem "isolation occupancy: conditioned fit stays positive" tags = [
    :slow,
] begin
    using Turing: sample, Prior
    import FlexiChains
    using BVDOutbreakSize: treatment_only_model

    ## A daily occupancy stock on later days, supplied as observed counts.
    isolation_history = (;
        days = [28, 29, 30, 31, 32, 33],
        counts = [206, 233, 258, 267, 283, 309],
    )
    chn = sample(
        treatment_only_model(33; isolation_history),
        Prior(), 100;
        chain_type = FlexiChains.VNChain, progress = false
    )
    C_T = vec(Array(chn[:C_T]))
    @test length(C_T) == 100
    @test all(isfinite, C_T)
    @test all(C_T .> 0)
end

@testitem "isolation occupancy: predictive path samples the counts" tags = [
    :slow,
] begin
    using Turing: sample, Prior
    import FlexiChains
    using BVDOutbreakSize: treatment_only_model

    ## Days but no counts: the occupancy is a predictive generator, so its
    ## per-day counts are sampled under the `treatment_state.isolation`
    ## submodel rather than conditioned.
    isolation_history = (; days = [28, 29, 30, 31, 32, 33], counts = Int[])
    chn = sample(
        treatment_only_model(33; isolation_history),
        Prior(), 50;
        chain_type = FlexiChains.VNChain, progress = false
    )
    ks = string.(collect(keys(chn)))
    @test any(k -> occursin("isolation", k), ks)
end

@testitem "isolation occupancy: empty history is a no-op" tags = [:slow] begin
    using Turing: sample, Prior
    import FlexiChains
    using BVDOutbreakSize: treatment_only_model

    ## With no isolation history the occupancy submodel scores nothing and
    ## adds no sampled occupancy keys.
    chn = sample(
        treatment_only_model(33),
        Prior(), 50;
        chain_type = FlexiChains.VNChain, progress = false
    )
    ks = string.(collect(keys(chn)))
    @test !any(k -> occursin("isolation.increments", k), ks)
    C_T = vec(Array(chn[:C_T]))
    @test all(isfinite, C_T)
    @test all(C_T .> 0)
end

@testsnippet CareCohorts begin
    using BVDOutbreakSize: bvd_in_care, clinical_stay_survival,
        _background_stay_survival, abscond_thinned,
        convolve_delay, discretise_censored, lognormal_meansd

    ## The two stays, the case-fatality ratio and the stay survival.
    death = discretise_censored(lognormal_meansd(8.0, 6.0), 60)
    recovery = discretise_censored(lognormal_meansd(15.0, 8.0), 60)
    cfr = 0.3
    stay = clinical_stay_survival(death, recovery, cfr)

    ## The stocks of a national series: in care, and not yet confirmed.
    function in_care(A, h, κ)
        x = reshape(A, 1, :)
        r = bvd_in_care(x, death, recovery, cfr, κ, h)
        ## The recoveries are the deaths with the two exits swapped.
        recoveries = bvd_in_care(x, recovery, death, 1 - cfr, κ, h).deaths
        return (; r..., recoveries, total = vec(r.in_care))
    end

    ## Every cohort followed a day at a time: of those carried in from the
    ## day before the unconfirmed abscond at `κ`, the rest of them are
    ## confirmed at `h`, and deaths and recoveries leave on their own clock.
    function follow(A, h, κ)
        n = length(A)
        unconfirmed, confirmed, absconds, exits = (zeros(n) for _ in 1:4)
        for a in 1:n
            u, c = 1.0, 0.0
            for d in 0:min(length(stay) - 1, n - a)
                t = a + d
                if d > 0
                    absconds[t] += A[a] * stay[d] * κ * u
                    u *= 1 - κ
                    c += h[t] * u
                    u *= 1 - h[t]
                end
                left = (d == 0 ? 1.0 : stay[d]) - stay[d + 1]
                exits[t] += A[a] * left * (u + c)
                unconfirmed[t] += A[a] * stay[d + 1] * u
                confirmed[t] += A[a] * stay[d + 1] * c
            end
        end
        return (; unconfirmed, confirmed, absconds, exits)
    end

    n = 260
    days = 1:n
    admitted = @. 12 * exp(-((days - 120)^2) / 2500) + 0.2 * (days < 180)
    changing = @. 0.02 + 0.5 / (1 + exp(-(days - 110) / 12))
end

@testitem "bvd_in_care matches cohorts followed day by day" setup = [
    CareCohorts,
] begin
    for κ in (0.0, 0.01, 0.1, 0.5), h in (fill(0.05, n), ones(n), changing)
        exact = follow(admitted, h, κ)
        got = in_care(admitted, h, κ)
        @test got.unconfirmed ≈ exact.unconfirmed
        @test got.total .- got.unconfirmed ≈ exact.confirmed
        @test got.deaths .+ got.recoveries ≈ exact.exits
    end
end

@testitem "bvd_in_care: confirmed patients are part of those in care" setup = [
    CareCohorts,
] begin
    for κ in (0.0, 0.01, 0.1, 0.9), h in (fill(0.3, n), ones(n), changing)
        got = in_care(admitted, h, κ)
        @test all(>=(0), got.unconfirmed)
        @test all(got.total .>= got.unconfirmed .- 1.0e-12)
    end
    ## Nobody is confirmed at a zero hazard, or on the day of admission.
    none = in_care(admitted, zeros(n), 0.02)
    @test none.total ≈ none.unconfirmed
    @test none.total ≈ convolve_delay(
        admitted, stay .* 0.98 .^ (0:(length(stay) - 1))
    )
    one_day = [10.0; zeros(n - 1)]
    first_day = in_care(one_day, fill(0.4, n), 0.02)
    @test first_day.total[1] == first_day.unconfirmed[1]
    @test first_day.total[2] > first_day.unconfirmed[2]
    ## Everyone leaves in the end, the absconded included.
    @test first_day.total[70] < 1.0e-9
    ## Rows are patches, and the exits and the unconfirmed are their sum.
    both = bvd_in_care(
        [admitted'; 2 .* admitted'], death, recovery, cfr, 0.02, changing
    )
    alone = in_care(admitted, changing, 0.02)
    @test both.in_care ≈ [alone.total'; 2 .* alone.total']
    for k in (:deaths, :unconfirmed)
        @test both[k] ≈ 3 .* alone[k]
    end
    ## With no absconding the exits are the plain convolutions.
    plain = in_care(admitted, changing, 0.0)
    @test plain.deaths ≈ convolve_delay(cfr .* admitted, death)
    @test plain.recoveries ≈ convolve_delay((1 - cfr) .* admitted, recovery)
    ## Confirming patients sooner leaves more of them to the clinical exits.
    exits(h) = sum(in_care(one_day, fill(h, n), 0.05).deaths)
    @test issorted(exits.((0.0, 0.1, 0.3, 0.6, 1.0)))
end

@testitem "care flows account for every admission" setup = [CareCohorts] begin
    ## Deaths, recoveries, rule-outs and absconds sum to the admissions once
    ## every cohort has left.
    long = [admitted; zeros(120)]
    h = [changing; fill(changing[end], 120)]
    ruleout = discretise_censored(lognormal_meansd(4.0, 2.0), 30)
    for κ in (0.0, 0.01, 0.1)
        care = in_care(long, h, κ)
        ruled_out = convolve_delay(long, abscond_thinned(ruleout, κ))
        background = convolve_delay(
            long, _background_stay_survival(ruleout, κ)
        )
        suspects = care.unconfirmed .+ background
        out = sum(care.deaths) + sum(care.recoveries) + sum(ruled_out) +
            κ * sum(suspects)
        @test out ≈ 2 * sum(long)
    end
end

@testitem "clinical_stay_survival is the share still in a bed" begin
    using BVDOutbreakSize: clinical_stay_survival
    death_pmf = [0.0, 0.3, 0.35, 0.2, 0.1, 0.05]
    recover_pmf = vcat(zeros(8), [0.15, 0.25, 0.3, 0.2, 0.1])
    S = clinical_stay_survival(death_pmf, recover_pmf, 0.45)
    @test S[1] ≈ 1.0
    @test all(diff(S) .<= 1.0e-12)
    @test S[end] ≈ 0.0 atol = 1.0e-9
    @test length(S) == max(length(death_pmf), length(recover_pmf))
end

@testitem "isolation abscond: driven by the suspect stock" begin
    using BVDOutbreakSize: treatment_flow_model
    using Turing: returned
    using Random: MersenneTwister
    ## The scored abscond flow is `κ · O_susp(t-1)` off the suspect stock
    ## `O_susp = demand − O_conf`. With no manual occupancy break the returned
    ## `suspect_incare` census is that stock.
    n = 40
    t = 1:n
    bvd_reports_daily = @. 20.0 * exp(-((t - 18.0)^2) / (2 * 6.0^2))
    bg_daily = @. 12.0 * exp(-((t - 18.0)^2) / (2 * 6.0^2))
    conf_hazard = fill(0.25, n)
    isolation_history = (;
        days = collect(10:2:38),
        counts = fill(50, length(10:2:38)),
    )
    model = treatment_flow_model(
        isolation_history, bvd_reports_daily, bg_daily,
        0.6, 0.4; conf_hazard_daily = conf_hazard
    )
    st = returned(model, rand(MersenneTwister(1), model))
    ab = st.abscond_daily
    κ = st.abscond_frac
    ## The suspect stock the abscond flow multiplies is the demand remainder
    ## after the confirmed stock, `O_susp = D − O_conf`.
    ## Reconstruct it from the returned demand and confirmed census, not from
    ## `suspect_incare`, so the pin still holds under a non-zero occupancy-break
    ## offset (the census carries the offset; the abscond stock does not).
    O_susp = st.demand .- st.confirmed_incare
    ## Day 1 has no prior stock, so no abscond outflow.
    @test ab[1] == 0
    ## Every later day is exactly the suspect stock lagged one day, scaled
    ## by the abscond fraction.
    @test all(abs(ab[i] - κ * O_susp[i - 1]) < 1.0e-9 for i in 2:n)
    ## With no occupancy break the returned suspect census is that same stock.
    @test st.suspect_incare ≈ O_susp
    ## The flow responds to the confirmed pool: with a non-zero
    ## hazard the confirmed sub-stock is populated, so the suspect stock sits
    ## strictly below the total demand and the abscond outflow is below
    ## `κ · demand(t-1)`.
    @test any(>(0), st.confirmed_incare)
    @test any(O_susp[i] < st.demand[i] - 1.0e-9 for i in 1:n)
end

@testitem "treatment flows: a large confirmation modifier stays valid" begin
    using BVDOutbreakSize: treatment_flow_model
    using Distributions: Normal
    using Turing: returned
    using Random: MersenneTwister
    ## The modifier scales the cumulative confirmation hazard, so no value
    ## of it takes the daily chance past one.
    n = 40
    t = 1:n
    bvd_reports_daily = @. 20.0 * exp(-((t - 18.0)^2) / (2 * 6.0^2))
    bg_daily = @. 12.0 * exp(-((t - 18.0)^2) / (2 * 6.0^2))
    isolation_history = (;
        days = collect(10:2:38),
        counts = fill(50, length(10:2:38)),
    )
    confirmed = map((0.0, 1.0, 3.0)) do γ
        model = treatment_flow_model(
            isolation_history, bvd_reports_daily, bg_daily,
            0.6, 0.4; conf_hazard_daily = fill(0.3, n),
            incare_confirm_log_prior = Normal(γ, 1.0e-6)
        )
        st = returned(model, rand(MersenneTwister(1), model))
        @test all(isfinite, st.confirmed_incare)
        @test all(st.confirmed_incare .<= st.demand .+ 1.0e-9)
        sum(st.confirmed_incare)
    end
    ## A larger modifier confirms more of the patients in care.
    @test issorted(confirmed)
    @test first(confirmed) < last(confirmed)
end

@testitem "treatment flows: scored with the flow dispersion" begin
    using BVDOutbreakSize: treatment_flow_model
    using Turing: loglikelihood, @varname
    using Random: MersenneTwister
    ## With no occupancy, capacity or census data the likelihood is the four
    ## flows alone, so it moves with the flow dispersion and not with the
    ## stock dispersion.
    n = 40
    t = 1:n
    bvd_reports_daily = @. 20.0 * exp(-((t - 18.0)^2) / (2 * 6.0^2))
    bg_daily = @. 12.0 * exp(-((t - 18.0)^2) / (2 * 6.0^2))
    empty = (; days = Int[], counts = Int[])
    days = collect(10:2:38)
    flow(c) = (; days, counts = fill(c, length(days)))
    m(k, k_flow) = treatment_flow_model(
        empty, bvd_reports_daily, bg_daily, 0.6, 0.4;
        admissions_history = flow(9), deaths_history = flow(2),
        ruleout_history = flow(4), absconded_history = flow(1),
        k_external = k, k_flow_external = k_flow
    )
    θ = rand(MersenneTwister(1), m(10.0, 10.0))
    @test loglikelihood(m(5.0, 10.0), θ) ≈ loglikelihood(m(500.0, 10.0), θ)
    @test !(loglikelihood(m(10.0, 5.0), θ) ≈ loglikelihood(m(10.0, 500.0), θ))
    ## Standalone, the flow dispersion is sampled apart from the stocks'.
    θs = rand(MersenneTwister(2), m(nothing, nothing))
    @test haskey(θs, @varname(log_inv_sqrt_k_flow))
    @test haskey(θs, @varname(disp_state.inv_sqrt_k))
end

@testitem "treatment flows: flow dispersion drawn about the stock dispersion" begin
    using BVDOutbreakSize: treatment_flow_model, treatment_flow_defaults
    using Turing: logprior, returned, @varname
    using Distributions: Normal, logpdf
    using Random: MersenneTwister
    ## log(1/sqrt(k_flow)) ~ Normal(log(1/sqrt(k)), log(3)/2): centred on
    ## the stocks' dispersion k, sampled directly. Only that term of the
    ## prior depends on k, so the change in log prior between two values of
    ## k is the change in that Normal's log density.
    σ = treatment_flow_defaults().flow_dispersion_sd
    @test σ ≈ log(3) / 2
    n = 40
    t = 1:n
    bvd_reports_daily = @. 20.0 * exp(-((t - 18.0)^2) / (2 * 6.0^2))
    bg_daily = @. 12.0 * exp(-((t - 18.0)^2) / (2 * 6.0^2))
    empty = (; days = Int[], counts = Int[])
    m(k) = treatment_flow_model(
        empty, bvd_reports_daily, bg_daily, 0.6, 0.4; k_external = k
    )
    θ = rand(MersenneTwister(4), m(300.0))
    x = θ[@varname(log_inv_sqrt_k_flow)]
    lp(k) = logpdf(Normal(-log(k) / 2, σ), x)
    @test logprior(m(300.0), θ) - logprior(m(30.0), θ) ≈ lp(300.0) - lp(30.0)
    @test returned(m(300.0), θ).k_flow ≈ exp(-2x)
    ## The offset is the log ratio of the flows' extra CV to the stocks'.
    ## A threefold ratio sits at two prior SDs.
    @test log(3) / σ ≈ 2
end

@testitem "occupancy split: sub-stock parameters sampled, stays positive" tags = [
    :slow,
] begin
    using Turing: sample, Prior
    import FlexiChains
    using BVDOutbreakSize: treatment_only_model

    ## Occupancy on days 28-33 with a published split on the last three days.
    ## On split days the two sub-stock censuses are scored instead of the total
    ## (a per-day total-or-split switch); the abscond fraction and the manual
    ## occupancy break-day step are sampled and stay in range. Day 32 is passed
    ## as a manual `occupancy_break_days`, so a break step is fitted there.
    ## The lab / confirmed stream is conditioned so the in-care confirmation
    ## hazard is non-zero and the split is identified (the coherent config).
    isolation_history = (;
        days = [28, 29, 30, 31, 32, 33],
        counts = [206, 233, 258, 267, 283, 309],
    )
    confirmed_incare = (; days = [31, 32, 33], counts = [120, 130, 140])
    suspect_incare = (; days = [31, 32, 33], counts = [147, 153, 169])
    confirmed_history = (; days = [28, 30, 32], counts = [40, 70, 110])
    lab_history = (; days = [28, 30, 32], counts = [120, 200, 320])
    chn = sample(
        treatment_only_model(
            33; isolation_history,
            confirmed_history, confirmed_cases = 110, lab_history,
            treatment_confirmed_incare_history = confirmed_incare,
            treatment_suspect_incare_history = suspect_incare,
            occupancy_break_days = [32]
        ),
        Prior(), 60;
        chain_type = FlexiChains.VNChain, progress = false
    )
    ks = string.(collect(keys(chn)))
    ## The manual occupancy break step (non-centred) is sampled, and the
    ## cut-off cumulative offset deterministic is exposed.
    @test any(k -> occursin("occupancy_step", k), ks)
    @test any(k -> occursin("occupancy_break", k), ks)
    @test !any(k -> occursin("total_break", k), ks)
    @test any(k -> occursin("abscond_frac", k), ks)
    ## With a non-zero borrowed hazard the in-care confirmation-rate modifier
    ## is sampled (its log parameter) and exposed as a finite positive
    ## deterministic ρ, the free lever the confirmed/suspected-in-care split
    ## identifies.
    @test any(k -> occursin("incare_confirm_log", k), ks)
    ρ_key = first(
        k for k in keys(chn)
            if occursin("incare_confirm_modifier", string(k))
    )
    ρ = vec(Array(chn[ρ_key]))
    @test all(isfinite, ρ)
    @test all(ρ .> 0)
    C_T = vec(Array(chn[:C_T]))
    @test all(isfinite, C_T)
    @test all(C_T .> 0)
    ## The abscond fraction stays a small non-negative loss-to-follow-up rate
    ## under the prior. Index by the chain key object itself (FlexiChains
    ## resolves the submodel-prefixed varname), not a reconstructed Symbol.
    ab_key = first(k for k in keys(chn) if occursin("abscond_frac", string(k)))
    ab = vec(Array(chn[ab_key]))
    @test all(ab .>= 0)
end

@testitem "occupancy split: predictive path samples sub-stock censuses" tags = [
    :slow,
] begin
    using Turing: sample, Prior
    import FlexiChains
    using BVDOutbreakSize: treatment_only_model

    ## Days but no counts on the split histories: the two sub-stock censuses
    ## are predictive generators, so their per-day increments are sampled
    ## under the `confirmed_incare_obs` / `suspect_incare_obs` submodels. The
    ## split is only identified when the in-care confirmation overlay is
    ## non-zero, so the lab/confirmed stream is conditioned to supply the
    ## hazard (the coherent config); without it the split would be unscored
    ## (the guarded path is covered separately below).
    isolation_history = (;
        days = [28, 29, 30, 31, 32, 33],
        counts = [206, 233, 258, 267, 283, 309],
    )
    confirmed_history = (; days = [28, 30, 32], counts = [40, 70, 110])
    lab_history = (; days = [28, 30, 32], counts = [120, 200, 320])
    chn = sample(
        treatment_only_model(
            33; isolation_history,
            confirmed_history, confirmed_cases = 110, lab_history,
            treatment_confirmed_incare_history = (;
                days = [31, 32, 33],
                counts = Int[],
            ),
            treatment_suspect_incare_history = (;
                days = [31, 32, 33],
                counts = Int[],
            )
        ),
        Prior(), 40;
        chain_type = FlexiChains.VNChain, progress = false
    )
    ks = string.(collect(keys(chn)))
    @test any(k -> occursin("confirmed_incare_obs.increments", k), ks)
    @test any(k -> occursin("suspect_incare_obs.increments", k), ks)
end

@testitem "occupancy split: empty split history is a no-op" tags = [:slow] begin
    using Turing: sample, Prior
    import FlexiChains
    using BVDOutbreakSize: treatment_only_model

    ## With no split history the two sub-stock census likelihoods score
    ## nothing (no days → no scored or sampled increments), so no
    ## split-observation keys appear, while the total-occupancy backbone
    ## still runs.
    isolation_history = (;
        days = [28, 29, 30, 31, 32, 33],
        counts = [206, 233, 258, 267, 283, 309],
    )
    chn = sample(
        treatment_only_model(33; isolation_history),
        Prior(), 50;
        chain_type = FlexiChains.VNChain, progress = false
    )
    ks = string.(collect(keys(chn)))
    @test !any(k -> occursin("confirmed_incare_obs.increments", k), ks)
    @test !any(k -> occursin("suspect_incare_obs.increments", k), ks)
    C_T = vec(Array(chn[:C_T]))
    @test all(isfinite, C_T)
    @test all(C_T .> 0)
end

@testitem "occupancy split: no lab data leaves it unscored and finite" tags = [
    :slow,
] begin
    using Turing: sample, Prior
    import FlexiChains
    using Random: MersenneTwister
    using Statistics: quantile
    using BVDOutbreakSize: treatment_only_model

    ## A published split census but no lab/confirmed data: the borrowed
    ## in-care confirmation hazard `τ_test · p_pos` is then structurally
    ## zero, so the modelled confirmed sub-stock is empty by construction.
    ## The split-census likelihood must no-op (the split is identified only
    ## in the joint where the lab pipeline exists) rather than score the
    ## observed confirmed-in-care against a zero sub-stock and blow up. The
    ## fit must run and stay finite, with no split-observation keys scored,
    ## and the split days fall back to the total-occupancy backbone.
    isolation_history = (;
        days = [28, 29, 30, 31, 32, 33],
        counts = [206, 233, 258, 267, 283, 309],
    )
    confirmed_incare = (; days = [31, 32, 33], counts = [120, 130, 140])
    suspect_incare = (; days = [31, 32, 33], counts = [147, 153, 169])
    chn = sample(
        MersenneTwister(1),
        treatment_only_model(
            33; isolation_history,
            treatment_confirmed_incare_history = confirmed_incare,
            treatment_suspect_incare_history = suspect_incare
        ),
        Prior(), 60;
        chain_type = FlexiChains.VNChain, progress = false
    )
    ks = string.(collect(keys(chn)))
    ## The split census is unscored (no sampled or scored sub-stock increments).
    @test !any(k -> occursin("confirmed_incare_obs.increments", k), ks)
    @test !any(k -> occursin("suspect_incare_obs.increments", k), ks)
    ## With a structurally-zero borrowed hazard the in-care confirmation-rate
    ## modifier is unidentified, so it is not sampled (ρ = 1, a no-op) rather
    ## than adding a vestigial dimension that only follows its prior.
    @test !any(k -> occursin("incare_confirm_log", k), ks)
    ## The total-occupancy backbone still runs and stays finite (no 1e45 blow-up
    ## from scoring against a structurally-zero confirmed sub-stock).
    C_T = vec(Array(chn[:C_T]))
    @test all(isfinite, C_T)
    @test all(C_T .> 0)
    ## The cut-off bed demand stays a finite, bounded stock (an incoherent
    ## config would otherwise diverge to ~1e45). About one prior draw in 600
    ## exceeds 1e6, so the bound is on a high quantile, not every draw. Index
    ## by the chain key object so FlexiChains resolves the submodel-prefixed
    ## varname.
    dem_key = first(
        k for k in keys(chn)
            if occursin("expected_bed_demand", string(k))
    )
    dem = vec(Array(chn[dem_key]))
    @test all(isfinite, dem)
    @test quantile(dem, 0.9) < 1.0e6
end

@testitem "occupancy split: occupancy outlasts the census (no-flow days)" begin
    using Turing: DynamicPPL
    using LogDensityProblems: logdensity
    using Random: seed!
    using BVDOutbreakSize: treatment_only_model

    ## A situation report that advances the occupancy/flow/case grid but leaves
    ## the suspect/confirmed in-care census frozen a day or two earlier (the
    ## 24-25 June gap: SitRep 042 extended occupancy/cases/lab but not the
    ## Tableau 6 split). The occupancy backbone and the daily flows run to the
    ## grid end (day 35) while the split census and the flow histories stop two
    ## days short (day 33). The per-day flow / split likelihoods must score only
    ## the days each history reports and skip the two trailing
    ## occupancy-only days cleanly: no day index reaches past the end of a
    ## shorter history, the split day-set is the census days alone (so the
    ## trailing occupancy days stay on the total-occupancy backbone), and the
    ## conditioned log density is finite.
    n = 35
    isolation_history = (;
        days = collect(28:35),
        counts = [206, 233, 258, 267, 283, 309, 301, 297],
    )
    ## Flows reported only to day 33 (two days short of the occupancy grid).
    admissions = (; days = [31, 32, 33], counts = [60, 55, 61])
    incare_deaths = (; days = [31, 32, 33], counts = [9, 14, 9])
    ruleouts = (; days = [31, 32, 33], counts = [34, 26, 36])
    absconded = (; days = [31, 32, 33], counts = [1, 6, 1])
    ## Census also reported only to day 33.
    confirmed_incare = (; days = [31, 32, 33], counts = [120, 130, 140])
    suspect_incare = (; days = [31, 32, 33], counts = [147, 153, 169])
    ## A lab / confirmed stream so the in-care confirmation hazard is non-zero
    ## and the split census is identified (scored, not the guarded no-op path).
    confirmed_history = (; days = [28, 30, 32], counts = [40, 70, 110])
    lab_history = (; days = [28, 30, 32], counts = [120, 200, 320])
    ## A manual occupancy break day (33), two days short of the grid end. The
    ## per-day break offset must stay finite across the trailing no-flow days,
    ## not index past the grid.

    model = treatment_only_model(
        n; isolation_history,
        treatment_admissions_history = admissions,
        treatment_deaths_history = incare_deaths,
        treatment_ruleout_history = ruleouts,
        treatment_absconded_history = absconded,
        treatment_confirmed_incare_history = confirmed_incare,
        treatment_suspect_incare_history = suspect_incare,
        occupancy_break_days = [33],
        confirmed_history, confirmed_cases = 110, lab_history
    )

    ## A prior draw plus a conditioned log-density evaluation exercises every
    ## per-day flow / split likelihood against the shorter histories. The
    ## occupancy runs to day 35 with the census ending at day 33, so this is the
    ## exact reported-occupancy / no-flow gap; any history indexed past its end
    ## (or a mis-scored trailing day) would throw a bounds error or return a
    ## non-finite value here.
    seed!(424242)
    vi = DynamicPPL.VarInfo(model)
    ldf = DynamicPPL.LogDensityFunction(model, DynamicPPL.getlogjoint, vi)
    lp = logdensity(ldf, collect(vi[:]))
    @test isfinite(lp)

    ## Several further prior draws: none trips a bounds / dimension error from
    ## the trailing occupancy-only days.
    for s in 1:5
        seed!(1000 + s)
        vi_s = DynamicPPL.VarInfo(model)
        @test isfinite(logdensity(ldf, collect(vi_s[:])))
    end
end

@testitem "cumulative_occupancy_offset: accumulates from the break day" begin
    using BVDOutbreakSize: cumulative_occupancy_offset
    iso_days = [10, 11, 12, 13, 14]
    ## Two manual break days: +5 from day 12, −3 from day 14. Δ is zero
    ## before the first break, then cumulates the steps at or before each
    ## iso day.
    Δ = cumulative_occupancy_offset(iso_days, [12, 14], [5.0, -3.0])
    @test Δ == [0.0, 0.0, 5.0, 5.0, 2.0]
    ## No break days is a no-op (all zeros).
    @test cumulative_occupancy_offset(iso_days, Int[], Float64[]) ==
        zeros(5)
end

@testitem "isolation occupancy: no break days sample no offset step" tags = [
    :slow,
] begin
    using Turing: sample, Prior
    import FlexiChains
    using BVDOutbreakSize: treatment_only_model

    isolation_history = (;
        days = [28, 29, 30, 31, 32, 33],
        counts = [206, 233, 258, 267, 283, 309],
    )
    chn = sample(
        treatment_only_model(33; isolation_history),
        Prior(), 50;
        chain_type = FlexiChains.VNChain, progress = false
    )
    ks = collect(keys(chn))
    ## The opt-in offset is off by default: no sampled step, offset pinned zero.
    @test !any(k -> occursin("occupancy_step", string(k)), ks)
    occ = only(filter(k -> occursin("occupancy_break", string(k)), ks))
    brk = vec(Array(chn[occ]))
    @test all(==(0), brk)
end

@testitem "isolation occupancy: a manual break day fits an offset step" tags = [
    :slow,
] begin
    using Turing: sample, Prior
    import FlexiChains
    using BVDOutbreakSize: treatment_only_model

    isolation_history = (;
        days = [28, 29, 30, 31, 32, 33],
        counts = [206, 233, 258, 267, 283, 309],
    )
    ## Opt in to a single break on day 31; a step is sampled and the cut-off
    ## cumulative offset is finite (non-zero prior draws).
    chn = sample(
        treatment_only_model(
            33; isolation_history,
            occupancy_break_days = [31]
        ),
        Prior(), 100;
        chain_type = FlexiChains.VNChain, progress = false
    )
    ks = collect(keys(chn))
    @test any(k -> occursin("occupancy_step", string(k)), ks)
    occ = only(filter(k -> occursin("occupancy_break", string(k)), ks))
    brk = vec(Array(chn[occ]))
    @test length(brk) == 100
    @test all(isfinite, brk)
    @test any(!=(0), brk)
end

@testitem "isolation occupancy: joint prior runs with the live data" tags = [
    :slow,
] begin
    using Turing: sample, Prior
    import FlexiChains
    using Random: Xoshiro
    using BVDOutbreakSize: load_observations, production_joint,
        default_breakpoint

    ## The headline joint scores the occupancy, bed and in-care streams.
    obs = load_observations()
    @test !isempty(obs.isolation_history.counts)
    m = production_joint(obs; breakpoint = default_breakpoint(obs))
    chn = sample(
        Xoshiro(1), m, Prior(), 30;
        chain_type = FlexiChains.VNChain, progress = false
    )
    C_T = vec(Array(chn[:C_T]))
    iso = vec(Array(chn[:expected_isolation_T]))
    dem = vec(Array(chn[:expected_bed_demand_T]))
    cap = vec(Array(chn[:bed_capacity]))
    @test length(C_T) == 30
    @test all(isfinite, C_T)
    @test all(C_T .> 0)
    @test all(isfinite, iso)
    @test all(iso .> 0)
    ## Occupancy is on the reported scale, the demand plus the
    ## reclassification offset, uncapped. The shortfall is the bed demand
    ## above the national beds.
    brk_key = only(
        filter(k -> occursin("occupancy_break", string(k)), collect(keys(chn)))
    )
    brk = vec(Array(chn[brk_key]))
    short = vec(Array(chn[:bed_shortfall_T]))
    @test all(isapprox.(iso, max.(dem .+ brk, 0.0); rtol = 1.0e-8, atol = 1.0e-6))
    @test all(isapprox.(short, max.(dem .- cap, 0.0); atol = 1.0e-6))
    @test all(short .>= 0)
    ## The severity skew is non-negative and admits BVD suspects at least as
    ## readily as the base (non-BVD rule-out) rate.
    skew = vec(Array(chn[:isolation_severity]))
    p_base = vec(Array(chn[:isolation_admission]))
    p_bvd = vec(Array(chn[:isolation_bvd_admission]))
    @test all(skew .>= -1.0e-9)
    @test all(p_bvd .>= p_base .- 1.0e-9)
    @test all(0 .<= p_bvd .<= 1)
end

@testitem "abscond_thinned leaves a PMF alone at zero hazard" begin
    using BVDOutbreakSize: abscond_thinned

    pmf = [0.5, 0.3, 0.15, 0.05]
    @test abscond_thinned(pmf, 0.0) == pmf
    @test sum(abscond_thinned(pmf, 0.0)) ≈ 1.0
end

@testitem "abscond_thinned discounts by cohort age, not calendar day" begin
    using BVDOutbreakSize: abscond_thinned

    pmf = [0.25, 0.25, 0.25, 0.25]
    κ = 0.1
    out = abscond_thinned(pmf, κ)
    ## Day `d` of a stay carries `(1 - κ)^d`, so the discount compounds with
    ## time in care and not with position on the grid.
    @test out ≈ [0.25 * (1 - κ)^d for d in 0:3]
    @test out[1] == pmf[1]
    @test issorted(out; rev = true)
    ## The mass removed is the abscond share, so what remains is what leaves
    ## clinically.
    @test sum(out) < 1.0
end
