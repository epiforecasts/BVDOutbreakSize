# Prior and latent-state submodels: the building blocks shared across the
# observation submodels and the joint composer. Each `@model` is one piece
# of the generative process — a single prior, a delay, the reproduction
# number, the generating infection process, or the onset staging — so it
# can be reused across composers without duplication. Delays are sampled
# from priors and discretised by `discretise_censored`. Nothing is fixed.

## `f(args...)` with no derivative passed back through it. Wraps work a
## submodel returns that reaches only `:=` quantities the fit reports, never
## a likelihood, so the gradient does not tape it. The work still runs,
## since `m()` reads these returns; a `:=` site skips its work with
## `_reporting` instead. Its rule is in `src/mooncake_rules.jl`. A wrapped
## value that reached a likelihood would get a wrong gradient, which the
## joint's rules-off comparison in `test/test_mooncake_rules.jl` checks for.
_detached(f, args...) = f(args...)

## True when the evaluation records `:=` values: chain rows, `Prior()` and
## `predict`. False under a `LogDensityFunction`, `m()` and `returned`, so a
## branch it guards compiles out of the gradient. It is the check
## DynamicPPL's own `:=` lowering makes before it stores a value, and it is
## not public in DynamicPPL.
_reporting(vi) = is_extracting_colon_eq_values(vi)

## --- Delay submodels (priors only, all delays sampled) -------------------

"""
Generic delay submodel parameterised by mean and SD, discretised to a
daily PMF over lags `0 … nmax` by double interval censoring of a
moment-matched LogNormal (see [`lognormal_meansd`](@ref) and
[`discretise_censored`](@ref)). The LogNormal CDF differentiates cleanly
under Mooncake, so this is the AD-safe discretisation route for every delay
in the renewal convolutions. The mean and SD carry weakly-informative
priors, so the delay is estimated rather than fixed. Returns
`(; pmf, dist, mean, sd)`.
"""
@model function censored_delay_model(nmax::Integer; mean_prior, sd_prior)
    delay_mean ~ mean_prior
    delay_sd ~ sd_prior
    dist = lognormal_meansd(delay_mean, delay_sd)
    return (;
        pmf = discretise_censored(dist, nmax), dist,
        mean = delay_mean, sd = delay_sd,
    )
end

"""
Generation-interval submodel, on the Gamma mean and SD. The source is the
Ebola virus disease serial interval as a generation-time proxy (fitted
gamma, mean 15.3 d, SD 9.3 d, n = 92 pairs; WHO Ebola Response Team 2014,
NEJM, Table 2). The source gives no interval on either, so each prior SD is
the sampling standard error of that estimate from 92 pairs:
`9.3 / √92 ≈ 0.97` d for the mean, and `≈ 1.0` d for the SD (the normal
approximation for a sample SD, with the Gamma's excess kurtosis `6/α`).
The priors are `gi_mean ~ Normal⁺(15.3, 0.97)`, 13.4–17.2 d at 95%, and
`gi_sd ~ Normal⁺(9.3, 1.0)`, 7.3–11.3 d, drawn independently. The Gamma
shape `α = (mean/sd)²` and scale `θ = sd²/mean` follow from them.

Discretised through the same double-interval-censoring route as the other
delays ([`discretise_censored`](@ref)). The lag-0 bin is dropped and the
remainder renormalised, left-truncating the generation interval at one day
so an infectee is infected strictly after its infector. Returns
`(; g, gi_mean, gi_sd, gi_alpha, gi_theta)`.
"""
@model function generation_interval_model(
        nmax::Integer;
        mean_prior = truncated(Normal(15.3, 0.97); lower = 1),
        sd_prior = truncated(Normal(9.3, 1.0); lower = 1)
    )
    gi_mean ~ mean_prior
    gi_sd ~ sd_prior
    α = (gi_mean / gi_sd)^2
    θ = gi_sd^2 / gi_mean
    ## Unchecked, so a proposal that overflows `gi_mean` (as the step-size
    ## search at the start of warm-up can) gives a non-finite density the
    ## sampler rejects rather than a `DomainError` at `θ = 0`.
    dist = Gamma(α, θ; check_args = false)
    pmf = discretise_censored(dist, nmax)
    g = pmf[2:end] ./ sum(pmf[2:end])
    return (; g, gi_mean, gi_sd, gi_alpha = α, gi_theta = θ)
end

"""
Natural-parameter Gamma delay submodel. Samples a Gamma shape `α` and
scale `θ` directly from the priors, builds `Gamma(α, θ)`, and discretises
to a daily PMF over lags `0 … nmax` by double interval censoring
([`discretise_censored`](@ref)), keeping the lag-0 bin, since an
onset-to-event delay can be same-day unlike the generation interval. This
carries a line-list delay reanalysis through on its natural parameters with
the reported posterior uncertainty. Returns
`(; pmf, dist, mean, sd, alpha, theta)`.
"""
@model function gamma_delay_model(nmax::Integer; alpha_prior, theta_prior)
    α ~ alpha_prior
    θ ~ theta_prior
    dist = Gamma(α, θ)
    return (;
        pmf = discretise_censored(dist, nmax), dist,
        mean = α * θ, sd = sqrt(α) * θ, alpha = α, theta = θ,
    )
end

"""
Onset-to-death delay as the convolution of two natural-parameter Gamma
atomic delays, onset→admission (`oa`) and admission→death (`ad`), each
sampled through [`gamma_delay_model`](@ref) and combined by convolving
their PMFs. This matches the companion line-list reanalysis, which fits the
atomic components rather than onset→death directly, so each atomic delay
keeps its own Gamma shape and scale prior with the reanalysis's reported
uncertainty. The convolved PMF is truncated back to lags `0 … nmax` and
renormalised. Returns `(; pmf, mean, sd, oa_mean, ad_mean)`.
"""
@model function onset_to_death_model(
        nmax::Integer;
        oa_alpha_prior, oa_theta_prior, ad_alpha_prior, ad_theta_prior
    )
    oa ~ to_submodel(
        gamma_delay_model(
            nmax; alpha_prior = oa_alpha_prior,
            theta_prior = oa_theta_prior
        )
    )
    ad ~ to_submodel(
        gamma_delay_model(
            nmax; alpha_prior = ad_alpha_prior,
            theta_prior = ad_theta_prior
        )
    )
    full = convolve_pmf(oa.pmf, ad.pmf)
    trimmed = full[1:(nmax + 1)]
    pmf = trimmed ./ sum(trimmed)
    return (;
        pmf, mean = oa.mean + ad.mean,
        sd = sqrt(oa.sd^2 + ad.sd^2), oa_mean = oa.mean, ad_mean = ad.mean,
    )
end

"""
[wilson1931](@citet) approximation to the continuous
median of a `Gamma` as a function of its `mean` and `sd`:
`median ≈ mean·(1 − sd²/(9·mean²))³`.
Smooth in the mean and SD with no quantile inversion, so it enters a
gradient-based likelihood cleanly, and accurate to a few percent for the
shapes here. Used to match the confirmed onset-to-sample convolution's
continuous median to the cohort's reported median.
"""
gamma_median_wh(mean::Real, sd::Real) = mean * (1 - sd^2 / (9 * mean^2))^3

"""
Onset-to-sample prior configuration from the NEJM DRC 2026 BVD cohort
[akilimali2026](@cite). The confirmed-positive onset-to-sample interval
(N = 129) was estimated as a continuous Gamma through the `epidist` marginal
model [epidist](@cite), correcting for double interval censoring and right
truncation, chosen over lognormal and Weibull by LOOIC. The cohort reports a
continuous mean of 7.4 d (95% CrI 5.3–13.5) and median of 4.8 d (95% CrI
3.46–7.84).

The confirmed onset→report→receipt convolution is grounded on its mean and
median. The mean is the sum of the two legs' means and the variance the
sum of their variances. The median follows by [`gamma_median_wh`](@ref).
Each is fitted to the reported value as a Normal observation whose SD is
the reported 95% CrI half-width over 1.96 (`mean_se`, `median_se`), so
the cohort's uncertainty enters directly and the constraint is soft.
Returns a NamedTuple
`(; mean_obs, mean_se, median_obs, median_se)` for
the `onset_to_sample` argument of [`bvd_joint`](@ref).
"""
function nejm_onset_to_sample(;
        mean::Real = 7.4,
        mean_se::Real = (13.5 - 5.3) / 2 / 1.96, median::Real = 4.8,
        median_se::Real = (7.84 - 3.46) / 2 / 1.96
    )
    return (; mean_obs = mean, mean_se, median_obs = median, median_se)
end

"""
Log-density grounding the confirmed onset-to-sample convolution on the cohort:
soft Normal fits of the convolution's continuous mean (the sum of the report
and receipt leg means) and continuous median (from [`gamma_median_wh`](@ref) of
the summed leg variances) to the reported `mean_obs`/`median_obs` with SDs
`mean_se`/`median_se`. The fixed Gaussian normalising constants are dropped,
so it is at most zero. Takes the two legs, or the convolution's own mean and
SD.
"""
function onset_to_sample_logweight(
        report_mean::Real, report_sd::Real,
        receipt_mean::Real, receipt_sd::Real, cfg
    )
    return onset_to_sample_logweight(
        report_mean + receipt_mean, sqrt(report_sd^2 + receipt_sd^2), cfg
    )
end

function onset_to_sample_logweight(mean::Real, sd::Real, cfg)
    med = gamma_median_wh(mean, sd)
    return -0.5 * ((cfg.mean_obs - mean) / cfg.mean_se)^2 -
        0.5 * ((cfg.median_obs - med) / cfg.median_se)^2
end

## --- Reproduction number ------------------------------------------------

"""
Weekly piecewise-linear log-scale reproduction number over `n` days, with
a smooth intervention ramp. Knots sit at weekly spacing
([`knot_days`](@ref)) and follow a Gaussian random walk with step SD
`sigma_rw`. Daily log-`R_t` is the linear interpolation between knots
([`interpolate_knots`](@ref)). An intervention at `breakpoint` (e.g. the
first WHO situation report) adds a sampled effect `intervention_effect`
shaped by a logistic ramp ([`sigmoid_ramp`](@ref)) of scale `ramp` (default
21 days, roughly the time a response takes to bite), so transmission
changes gradually rather than instantly. `breakpoint = missing` drops the
term. `Rt = exp.(log_Rt)`.

The knots after the first are sampled as `log_Rt_knots`, the total
log-`R_t` on each knot day with the ramp included. The walk is centred on
those knots net of the ramp ([`shifted_random_walk`](@ref)), so the prior is
the same random walk plus ramp. The data pin the total level, and in these
coordinates the effect moves it only through the ramp's shape between
knots.

The walk base `log_R0` is not sampled here. It is passed in, derived
forward from the sampled growth rate `r` and the generation interval
through Euler–Lotka (`R0 = r_to_R0(r, g)` in [`infection_model`](@ref)),
so the prior sits on the growth rate instead (see
[`exponential_growth_model`](@ref)). That single growth source pins both
the established reproduction number and, through the renewal seeding, the
cryptic exponential phase. The grid days before the renewal start are
filled by the analytic cryptic exponential and are unused by the walk,
which clamps to `R0` before its first knot.

The random-walk step SD prior is a half-normal SD 0.1, so the weekly
log-`R_t` is unlikely to change by more than about 20% (two SD ≈ 0.2) from
one week to the next. The walk starts at `rt_start`, so every knot sits in
the observed window rather than drifting over the unobserved pre-report
stretch.

The intervention effect is constrained non-positive
(`truncated(Normal(0, 0.4); upper = 0)`). A declared WHO response (case
finding, isolation, vaccination) can only reduce transmission or leave it
unchanged. The half-normal admits anything from no effect (mode) to a
substantial decline.

With `forecast` a [`ForecastHorizon`](@ref) the walk runs past `n` on
knots a week apart ([`future_knot_days`](@ref)), with standard-normal
innovations `z_future` scaled by the same `sigma_rw`, and the ramp carries
on. `Rt` then covers the horizon too.

Returns `(; Rt, log_R, days, sigma_rw, log_R0, intervention_effect)`,
with `log_R` the walk's knots net of the ramp, `log_R0` first.
"""
@model function rt_walk_model(
        n::Integer, log_R0_base::Real;
        week::Integer = 7,
        breakpoint::Union{Missing, Real} = missing,
        rt_start::Integer = 1,
        ramp::Real = RT_INTERVENTION_RAMP,
        sigma_prior = truncated(Normal(0, 0.1); lower = 0),
        effect_prior = truncated(Normal(0, 0.4); upper = 0),
        forecast::Union{Nothing, ForecastHorizon} = nothing
    )
    days = knot_days(n; week, start = rt_start)
    nb = length(days)
    ## The established `R0` at the genetic bound is the base the walk grows
    ## from. It is derived and passed in, not sampled here, and tracked as a
    ## deterministic so it stays available on the chain.
    log_R0 := log_R0_base
    sigma_rw ~ sigma_prior
    intervention_effect ~ effect_prior
    ng = n + horizon_days(forecast)
    ramp_shape = sigmoid_ramp(ng, breakpoint; ramp)
    ## The total log-Rt on the knot days after the first, ramp included. A
    ## single knot still draws one value so the chain key exists; it is
    ## unused.
    shift = intervention_effect .* ramp_shape[days[min(2, nb):nb]]
    log_Rt_knots ~ shifted_random_walk(log_R0, sigma_rw, shift)
    log_R = vcat(log_R0, log_Rt_knots[1:(nb - 1)] .- shift[1:(nb - 1)])
    ## Past the cut-off the walk continues from its last fitted knot, one
    ## knot a week, with innovations of its own step size. They are a new
    ## variable, so the fitted knots and their density are untouched.
    if forecast !== nothing
        fdays = future_knot_days(n, horizon_days(forecast); week)
        z_future ~ product_distribution(fill(Normal(0, 1), length(fdays)))
        log_R = vcat(log_R, log_R[end] .+ cumsum(sigma_rw .* z_future))
        days = vcat(days, fdays)
    end
    log_Rt = interpolate_knots(log_R, days, ng)
    log_Rt = log_Rt .+ intervention_effect .* ramp_shape
    Rt = exp.(log_Rt)
    return (; Rt, log_R, days, sigma_rw, log_R0, intervention_effect)
end

## --- Seeding and the generating infection process -----------------------

"""
Molecular-clock growth-and-size prior for the renewal cryptic phase.
Samples the exponential growth rate `r` (the primary epidemiological
assumption, placed on the genetic doubling time) and the generation count
`m`, then exposes

```math
\\tau = \\log 2 / r,\\qquad T_\\text{cryptic} = m\\,G,
\\qquad C_T = e^{r T_\\text{cryptic}},
```

as deterministics, with `G` the mean generation interval. `T = m·G` is the
cryptic-phase duration (origin → renewal start). `m` counts the
transmission generations during the cryptic phase, and a single import
grows over them to a daily incidence `C_T` at the renewal start. The
composer ([`infection_model`](@ref)) adds the observation span
`τ_obs = n − renewal_start` to get the total outbreak age
`T_total = m·G + τ_obs`, which carries the genetic seeding bound
([`genetic_seeding_model`](@ref)).

The growth rate carries the prior
`r ~ LogNormal(log(log2 / M_PRIOR_DOUBLING_DAYS), 0.30)`, with median
doubling time (11.7 d) matching the BEAST X estimate (mbalaplacide2026,
exponential growth model, 95% HPD 6.8–17.5). The log-SD 0.30 is a quarter
wider than the ≈0.24 that HPD implies, because the HPD is conditional on a
single-rate coalescent, which the field epidemiology contradicts
(kupferschmidt2026). The earlier ten-genome reanalysis the BEAST X rate
supersedes put the doubling time at 15.2–24.5 d (cuomodannenburg2026). The
induced doubling-time prior is `LogNormal(log 11.7, 0.30)`, 6.5–21.1 d at
95%, which contains the HPD and reaches into that earlier range. The first reproduction
number is derived forward from this `r` and our generation interval through
Euler–Lotka (`R0 = r_to_R0(r, g)` in [`infection_model`](@ref)), so the
cryptic exponential phase and the established renewal share one growth
source.

`m ~ truncated(Normal(2.75, 1.2); lower = 0)` counts the transmission
generations between the index infection and the renewal start, so the
origin sits `T = m · G` days back and the cryptic phase grows one infection
per day there to `C_T = exp(r · T)` per day at the renewal start.

The centre puts the origin in mid-February 2026, 2.75 generation intervals
before the renewal start. The 90% prior origin runs mid-January to
mid-March, so the traced 25 January 2026 index death (kupferschmidt2026)
sits at about the 87th percentile rather than at the centre. It is the
earliest chain field work reached, which bounds the origin rather than
dating it. The genetic TMRCA (mbalaplacide2026) is a lower bound consistent
with an origin that early. The 99th percentile seed is about 150 infections
per day, against a fitted outbreak of order ten thousand in total.

In the renewal, `C_T` is the prior seed at the renewal start, which the
renewal recursion grows forward under `R_t`. Pass `m_prior` to override.
Returns `(; τ, r, m, T, C_T, G)`.
"""
@model function exponential_growth_model(
        g::AbstractVector;
        r_prior = LogNormal(log(log(2) / M_PRIOR_DOUBLING_DAYS), 0.3),
        m_prior = truncated(Normal(2.75, 1.2); lower = 0)
    )
    r ~ r_prior
    m ~ m_prior
    ## Mean generation interval, the unit `m` is counted in. `g` is indexed
    ## from one day, so the mean is `Σ i·g[i]`.
    G := sum(i * g[i] for i in eachindex(g))
    τ := log(2) / r
    ## Outbreak age is generations times the generation interval, so it does
    ## not depend on `r`.
    T := m * G
    ## Daily incidence at the renewal start, grown from one infection per day
    ## at the origin over `T` days at the cryptic rate.
    C_T := exp(r * T)
    return (; τ, r, m, T, C_T, G)
end

"""
Generating infection process for the two-phase renewal seeding. Samples
the generation interval and the cryptic exponential growth rate `r` (the
prior sits on `r`, the molecular-clock growth, in
[`exponential_growth_model`](@ref)), derives the established reproduction
number `R0` (= the first `R_t`) forward from that `r` and the generation
interval through Euler–Lotka (`R0 = r_to_R0(r, g)`), and passes `log R0` as
the walk base to the reproduction-number submodel. The cryptic phase and
the established renewal therefore share one growth source.

The renewal runs only over the observation window
`[renewal_start, cut-off]`, where `renewal_start` is the genetic-TMRCA grid
day `rt_start` (the day the reproduction-number walk starts, before which
`R_t` is held flat). The cryptic exponential phase from the origin to the
renewal start is analytic and off the renewal grid except for the days
needed as recursion history. The seed at the renewal start is the daily
incidence the cryptic phase reaches, `C_T = e^{r·m·G}`
([`seed_at_renewal_start`](@ref)), where `m` counts the transmission
generations during the cryptic phase. The magnitude is referenced to the
origin, so a larger `r` raises both the seed and the derived `R0` and the
two compound. A cut-off-referenced seed `C_T e^{−r·τ_obs}` would instead put
`r` into the seed and the renewal growth in opposing directions, opening a
flat ridge along which `R0` slides to 1. The grid days
`1 … renewal_start` are filled smoothly by the cryptic exponential curve at
rate `r` ending at `C_T` ([`seed_infections`](@ref)), giving the recursion a
full generation interval of differentiable history. The renewal recursion
([`renewal_infections`](@ref)) then grows the trajectory over
`renewal_start+1 … n` under the time-varying `R_t`, depleting a pool of
`population`. The default is the summed 2019 INS resident population of the
eight affected provinces ([`PROVINCE_SOURCE_POPULATIONS`](@ref)).

The total outbreak age is `T = m·G + τ_obs` (cryptic duration plus the
observation span `τ_obs = n − renewal_start`). The genetic seeding bound is
applied to this total `T` at the composer. The renewal start sits a small
lead after the genetic TMRCA day, past the TMRCA uncertainty where
sustained transmission is confident, so `τ_obs < tmrca_days` and the
censored bound `tmrca ~ censored(Normal(T, sd); upper = tmrca_days)` stays
informative. It pulls the origin to sit at or before the MRCA, so the
cryptic duration `m·G` cannot be too short.

The realised cut-off size is `C_T = cumulative[n]`. The `breakpoint` is
forwarded to the reproduction-number submodel. Returns
`(; infections, cumulative, Rt, g, seed_at_renewal_start, population, m, τ,
R0, r0, r, doubling_time_initial, T, C_T, C_T_prior, doubling_time,
seeding_age)`, where `r`/`doubling_time` are the current growth derived from
the cut-off reproduction number net of depletion ([`adjusted_rt`](@ref))
through forward Euler–Lotka (so `r` is sign-consistent with that `R_T` by
construction), `r0` the cryptic rate
implied by `R0`, and `seeding_age` is diagnostic only.

With `forecast` a [`ForecastHorizon`](@ref) the walk and the renewal run
past the cut-off `n` and `infections`, `cumulative` and `Rt` cover the
horizon. Every quantity named for the cut-off is still read at day `n`.
"""
@model function infection_model(
        n::Integer;
        breakpoint::Union{Missing, Real} = missing,
        rt_start::Integer = 1,
        rt_walk_start::Integer = rt_start,
        rt = rt_walk_model,
        gi = generation_interval_model,
        growth = exponential_growth_model,
        gi_nmax::Integer = cdf_nmax(Gamma(2.71, 5.65)),
        population::Real = float(sum(PROVINCE_POPULATIONS)),
        forecast::Union{Nothing, ForecastHorizon} = nothing
    )
    gi_state ~ to_submodel(gi(gi_nmax))
    g = gi_state.g
    ## One growth source. The prior is on the cryptic exponential growth rate
    ## `r`, and the established reproduction number `R0` (the walk base) is
    ## derived forward from it through Euler–Lotka.
    growth_state ~ to_submodel(growth(g))
    r_clock = growth_state.r
    R0 = r_to_R0(r_clock, g)
    ## The random walk's first knot sits at `rt_walk_start`, decoupled from
    ## the renewal start. The renewal seeds and grows from the genetic-TMRCA
    ## renewal start, but `R_t` is held flat at `R0` until the first
    ## situation report, because before any case or death surveillance the
    ## dynamics are unidentified and a free walk there only adds unsupported
    ## drift. `rt_walk_start` defaults to `rt_start`.
    fkw = forecast === nothing ? (;) : (; forecast)
    rt_state ~ to_submodel(
        rt(n, log(R0); breakpoint, rt_start = rt_walk_start, fkw...)
    )
    Rt = rt_state.Rt
    ## The renewal-start seed is the daily incidence `C_T = exp(r·T)` reached
    ## after the cryptic phase's `m` generations. Grid days
    ## `1…renewal_start` are filled with the cryptic exponential curve at
    ## rate `r` ending at that seed, a full generation interval of history,
    ## and the renewal then runs forward from `renewal_start+1`.
    renewal_start = clamp(rt_start, 1, n)
    τ_obs = n - renewal_start
    seed0 = seed_at_renewal_start(growth_state.C_T)
    seed_vec = seed_infections(seed0, r_clock, renewal_start)
    infections = renewal_infections(Rt, g, seed_vec, population)
    cumulative = cumsum(infections)
    ## Total outbreak age: cryptic duration (m generations) plus the span.
    T_total = growth_state.T + τ_obs
    ## Current growth rate at the cut-off, derived from the cut-off
    ## reproduction number net of depletion and the generation interval
    ## through forward Euler–Lotka, the inverse of the `r_to_R0` above. This
    ## makes the reported growth rate consistent with the adjusted `R_T` by
    ## construction, so `r < 0` iff `R_T < 1`. The realised last-two-days
    ## slope is not used: the intervention ramp depresses the final renewal
    ## step, so that slope can disagree in sign with `R_T`. Only `:=`
    ## quantities read it, so the gradient does not tape it.
    r = _detached(_cutoff_growth_rate, Rt, cumulative, population, g, n)
    return (;
        infections, cumulative, Rt, g, seed_at_renewal_start = seed0,
        population,
        m = growth_state.m, τ = growth_state.τ, R0, r0 = r_clock, r,
        doubling_time_initial = doubling_time(r_clock),
        T = T_total, C_T = cumulative[n],
        C_T_prior = growth_state.C_T, doubling_time = doubling_time(r),
        seeding_age = seeding_age(upto(cumulative, n), n),
    )
end

## Growth rate at the cut-off `n` from the reproduction number net of the
## depletion of `population`.
function _cutoff_growth_rate(Rt, cumulative, population, g, n)
    fraction = pool_fraction(view(cumulative, 1:n), population)
    return euler_lotka_r(only(adjusted_rt(Rt, fraction, n:n)), g)
end

"""
Onset-incidence submodel. Convolves the renewal infections with the sampled
incubation-period PMF to get daily symptom-onset incidence, computed once
per draw and reused by every downstream observation stream. The incubation
delay submodel is injected. The incubation period cannot be fitted from the
BDBV line list (no exposure dates), so it follows the MacNeil et al. (2010)
Bundibugyo estimate from the 2007 Uganda outbreak, mean 6.3 d (95% CI
5.2-7.3, n = 24). The mean prior `Normal(6.3, 0.54)` reproduces that 95% CI
(SD = CI half-width / 1.96). MacNeil give no interval on the spread, so the
SD prior is a weakly-informative choice centred on the CV-implied spread
(≈ 3.5 d). Returns
`(; onsets, incubation_pmf, incubation_mean, incubation_sd)`.
"""
@model function onset_incidence_model(
        infections::AbstractVector;
        incubation = (nmax) -> censored_delay_model(
            nmax;
            mean_prior = truncated(Normal(6.3, 0.54); lower = 1),
            sd_prior = truncated(Normal(3.5, 0.8); lower = 1)
        ),
        incubation_nmax::Integer = cdf_nmax(lognormal_meansd(6.3, 3.5))
    )
    inc_state ~ to_submodel(incubation(incubation_nmax))
    onsets = convolve_delay(infections, inc_state.pmf)
    return (;
        onsets, incubation_pmf = inc_state.pmf,
        incubation_mean = inc_state.mean, incubation_sd = inc_state.sd,
    )
end

## --- Genetic seeding bound ----------------------------------------------

"""
One-sided molecular-clock seeding bound on the outbreak age `T` (see
[`infection_model`](@ref)). The TMRCA is treated as a right-censored, noisy
reading of the seeding time, so deeper or wider sampling only pushes it
older. The likelihood contributes `P(read ≥ tmrca_days)`.
`tmrca_days = missing` makes the submodel a no-op.
"""
@model function genetic_seeding_model(
        T::Real,
        tmrca_days::Union{Missing, Real}; tmrca_days_sd::Real = 16.0
    )
    if !ismissing(tmrca_days)
        tmrca_days ~ censored(Normal(T, tmrca_days_sd); upper = tmrca_days)
    end
    return (; T, tmrca_days_sd)
end

## --- Shared nuisance priors ---------------------------------------------

"""
Case-fatality ratio prior. Default `Beta(6.6, 13.4)` has mean ≈ 0.33,
matching the CDC summary for past BVD outbreaks. Used by the deaths and
deaths-among-exports streams.
"""
@model function cfr_model(; cfr_prior = Beta(6.6, 13.4))
    CFR ~ cfr_prior
    return (; CFR)
end

"""
Prior on the mean daily traveller volume from the source area to Uganda.
Default centred on `ITURI_DAILY_TRAVEL` with SD `ITURI_DAILY_TRAVEL_SD`,
truncated at zero. Sets the per-capita travel rate for the exports stream.
"""
@model function traveller_volume_model(;
        mean::Real = ITURI_DAILY_TRAVEL,
        sd::Real = ITURI_DAILY_TRAVEL_SD
    )
    daily_travellers ~ truncated(Normal(mean, sd); lower = 0)
    return (; daily_travellers)
end

"""
Ascertainment of the suspected-death stream ([`deaths_model`](@ref)), the
fraction `p_death` of true BVD deaths that enter the INSP suspected-death
count by the cut-off. The suspected-death definition is
symptomatic-then-deceased, so a fatal BVD infection only counts once the
death is reported, and not every BVD death is captured. The expected BVD
suspected deaths are `p_death · CFR` of the onset-to-death-convolved
infections, the death analogue of the suspected-case ascertainment `p_drc`
([`pooled_ascertainment_model`](@ref)).

The default `Normal(logit(0.9), 0.5)` on the logit scale is informative and
centred on a high ascertainment, since a death is a salient event in an
Ebola response and is reported more reliably than a living suspected case
(`p_drc ≈ 0.75`). The SD 0.5 gives a 90% prior interval of roughly
0.80–0.95. `p_death` is weakly identified on its own, trading off with the
CFR for the suspected-death level, so it leans on this prior. The
export-death stream and the CFR prior pin the CFR separately. Pass
`ascertainment_prior` to override. Returns `(; p_death, logit_p_death)`.
"""
@model function death_ascertainment_model(;
        ascertainment_prior = Normal(logit(0.9), 0.5)
    )
    logit_p_death ~ ascertainment_prior
    p_death := logistic(logit_p_death)
    return (; p_death, logit_p_death)
end

"""
Background case-fatality ratio `cfr_bg` for the non-BVD suspected-death
background ([`deaths_model`](@ref)). The per-day background suspected
deaths are `cfr_bg · λ_bg_v`, a background CFR applied to the per-day
non-BVD suspected-case rate ([`test_positivity_model`](@ref)). A non-BVD
suspected case (other severe febrile or haemorrhagic illness that meets the
suspect definition) carries its own fatality risk, and `cfr_bg` is the
share of that background pool reported as a suspected death.

Tying the death background to the case background rather than giving deaths
a free rate of their own removes the degeneracy that keeps a free
`λ_bg_death` switched off. The case background is pinned by the laboratory
positivity link, so scaling it by `cfr_bg` gives the death background a
level and time profile without a second free rate competing with outbreak
size. The default `Beta(2, 18)` (mean ≈ 0.10, 90% ≈ 0.02–0.23) is weakly
informative and sits well below the BVD CFR (`Beta(6.6, 13.4)`, mean
≈ 0.33), since non-BVD suspect illness is less lethal. Pass `cfr_prior`
to override. Returns `(; cfr_bg)`.
"""
@model function background_cfr_model(; cfr_prior = Beta(2.0, 18.0))
    cfr_bg ~ cfr_prior
    return (; cfr_bg)
end

"""
Test-positivity machinery shared by the suspected- and confirmed-case
streams. Samples

- `λ_bg` — the per-day non-BVD background suspected-case rate, on a
  half-normal scale. Drives the suspected/confirmed contrast: suspected
  cases mix the BVD onset-to-report signal with this additive background,
  while the laboratory pipeline only confirms the BVD share.
- `τ_test` — the fraction of suspected cases that are sampled and routed
  to the laboratory pipeline.

The default `λ_bg` prior is a half-normal
`truncated(Normal(0, 1.0); lower = 0)`. Its total contribution to the
expected suspected-case count over the grid is `λ_bg · T`, with `T` the
seeding-to-cut-off span. The prior is informative because `λ_bg` is
degenerate with outbreak size (the per-vintage reported mean mixes the
`p_drc`-scaled BVD increment with `λ_bg · Δt`), and a diffuse prior lets the
background absorb arbitrarily many suspected cases and opens a second
posterior mode in which it explains the majority of them. With SD 1.0 the
median background is ≈ 0.67/day and the 95% prior bound ≈ 2.0/day, a modest
minority of the ≈ 1077 suspected cases observed by the last stable
suspected-case vintage while still admitting a genuine non-BVD signal. Pass
`lambda_prior` to override. `τ_test` defaults to `Beta(5, 2)`
(mean ≈ 0.71).

The derived per-suspected positivity is exposed inside
[`reported_cases_model`](@ref). The per-test positivity inside
[`confirmed_cases_model`](@ref). Returns `(; λ_bg, τ_test)`.
"""
@model function test_positivity_model(;
        lambda_prior = truncated(Normal(0.0, 1.0); lower = 0),
        fraction_tested_prior = Beta(5.0, 2.0)
    )
    λ_bg ~ lambda_prior
    τ_test ~ fraction_tested_prior
    return (; λ_bg, τ_test)
end

"""
Base treatment-admission probability for the isolation-occupancy stream
([`treatment_flow_model`](@ref)). Samples `p_iso`, the fraction of
ascertained suspected cases that are admitted to and retained in an
isolation/treatment bed at the base (non-BVD rule-out) intensity, so the
modelled bed occupancy is `p_iso` times the survival-convolution of the
admission inflow. BVD suspects are admitted at a higher rate skewed up from
this base by a severity log-odds ([`isolation_severity_model`](@ref)),
since triage admits the sicker patients and BVD presents more severely.

The default `Beta(2, 2)` is weakly informative on `(0, 1)` with mean ½ and
no mass piled at the bounds. `p_iso` is partially confounded with the
length-of-stay mean for the occupancy level (Little's law, mean occupancy
≈ `p_iso · admissions · (E[LOS] + 1)`), so the length-of-stay prior carries
the duration and `p_iso` absorbs the admission/retention fraction. The
length-of-stay also sets the lag and smoothing of occupancy relative to the
inflow, which the daily occupancy series identifies. Pass `p_prior` to
override. Returns `(; p_iso)`.
"""
@model function isolation_admission_model(; p_prior = Beta(2.0, 2.0))
    p_iso ~ p_prior
    return (; p_iso)
end

"""
Severity skew for isolation admission ([`treatment_flow_model`](@ref)).
Samples `δ_iso ≥ 0`, the log-odds by which a BVD suspect is more likely to be
admitted to and retained in an isolation bed than a non-BVD rule-out at the
same base intensity `p_iso` ([`isolation_admission_model`](@ref)), so the BVD
admission probability is `logistic(logit(p_iso) + δ_iso)`. Admission cannot
condition on the unobserved BVD status of a suspect. The skew instead
represents the net effect of severity-based triage, where the sicker
patients are isolated and BVD presents more severely, enriching BVD among
the admitted. The non-negative truncation keeps a BVD suspect at least as
likely to be admitted as a rule-out.

The isolation stream observes only total occupancy, so the skew is weakly
identified and the half-normal `truncated(Normal(0, 0.75); lower = 0)`
carries most of the weight. `δ_iso = 0` recovers a shared admission rate.
Pass `logodds_prior` to override. Returns `(; δ_iso)`.
"""
@model function isolation_severity_model(;
        logodds_prior = truncated(Normal(0.0, 0.75); lower = 0)
    )
    δ_iso ~ logodds_prior
    return (; δ_iso)
end

"""
Time-varying isolation/treatment-bed capacity over the daily grid: the
supply-limited occupancy stream ([`treatment_flow_model`](@ref)) uses
`C(t)` as the ceiling the latent bed demand saturates against on each day.
Beds are added over the response and occasionally withdrawn, so capacity
is not fixed.

The log capacity is a local linear trend on weekly knots, linearly
interpolated to the daily grid. The weekly log growth `g_k` starts at
`growth0` and follows a random walk with innovation SD `σ_growth`, and the
log capacity accumulates it:

```math
g_k = g_0 + σ_{growth} \\sum_{j \\le k} z_j, \\qquad
\\log C_k = \\log C_0 + \\sum_{j \\le k} g_j, \\qquad z_j \\sim \\mathrm{N}(0, 1).
```

The walk is non-centred. The priors are `g_0 ~ N(0, 0.05)`,
`σ_growth ~ N⁺(0, 0.05)` and `C_0 ~ LogNormal(log 450, 0.42)`. The
implied-capacity series the isolation submodel fits pins `C(t)` on the
days a rate is published.

The capacity first moves over the first week, at `g_1 = g_0 + σ_growth z_1`,
and `g_0` never acts on its own. The likelihood therefore sees `g_0` and
`z_1` only through their sum, and sampling both leaves a direction no data
inform, which the sampler meets as a ridge. The sampled `growth0` is that
first week's growth `g_1`, drawn from its exact prior
`N(μ, √(s² + σ_growth²))` given the `N(μ, s)` `growth_prior`, and `z`
carries the steps after it. The model is the same and has one dimension
fewer. `growth_prior` must therefore be a `Normal`. With a single knot
there is no first week and `growth0` keeps `growth_prior`.

Knots run only from `start`, the first day with occupancy or capacity data,
and capacity is flat at `C0` before it. Off-window capacity carries no
likelihood, so walking it there would add unidentified innovations. Pass
`start = 1` for knots over the whole grid, or `week` to change the knot
spacing. A single national capacity cannot represent local saturation, one
province full while another has slack. Pass `baseline_prior`,
`growth_prior` or `growth_sd_prior` to override. Returns
`(; C, C0, growth)` with `C` a length-`n` vector and `growth` the weekly
log growth.

With a `cutoff` before the grid end the fitted knots end at `cutoff` and
the trend continues past it on knots a week apart, its growth walking on
from the last fitted value.
"""
@model function bed_capacity_walk_model(
        n::Integer; start::Integer = 1,
        week::Integer = 7,
        baseline_prior = LogNormal(log(450.0), 0.42),
        growth_prior::Normal = Normal(0.0, 0.05),
        growth_sd_prior = truncated(Normal(0.0, 0.05); lower = 0),
        cutoff::Union{Nothing, Integer} = nothing
    )
    C0 ~ baseline_prior
    σ_growth ~ growth_sd_prior
    ## The fitted knots end at the cut-off. A grid running past it continues
    ## the trend on future knots a week apart with innovations `z_future`.
    nc = something(cutoff, n)
    s = clamp(Int(start), 1, nc)
    days = knot_days(nc; week = week, start = s)
    nb = length(days)
    ## `growth0` is the first week's growth, the base growth plus the first
    ## step. The likelihood sees only that sum, so it is drawn from the sum's
    ## exact prior and the step is not sampled on its own.
    growth0 ~ nb > 1 ?
        Normal(growth_prior.μ, sqrt(growth_prior.σ^2 + σ_growth^2)) :
        growth_prior
    z ~ filldist(Normal(0, 1), max(nb - 2, 1))
    later = σ_growth .* cumsum(z[1:max(nb - 2, 0)])
    growth = nb > 1 ? growth0 .+ vcat(zero(eltype(later)), later) :
        growth0 .+ later
    log_knots = vcat(zero(growth0), cumsum(growth))
    if cutoff !== nothing && n > nc
        fdays = future_knot_days(nc, n - nc; week)
        z_future ~ filldist(Normal(0, 1), length(fdays))
        g_last = isempty(growth) ? growth0 : growth[end]
        future_growth = g_last .+ σ_growth .* cumsum(z_future)
        log_knots = vcat(log_knots, log_knots[end] .+ cumsum(future_growth))
        days = vcat(days, fdays)
    end
    walk = interpolate_knots(log_knots, days, n)
    C = C0 .* exp.(walk)
    return (; C, C0, growth)
end

"""
Per-patch shares of the national isolation-bed capacity, for the province
bed and occupancy splits in [`treatment_flow_model`](@ref). Each patch's
capacity on day `t` is the national walk `C(t)` times a share centred on
the patch's modelled cumulative admissions to that day,

```math
s_p(t) \\propto \\bigl(A_p(t) + a_0\\bigr) \\exp(\\delta_p),
\\qquad \\boldsymbol{\\delta} = Q \\mathbf{y},
\\qquad y_j \\sim \\mathrm{N}(0, \\tau_{cap}^2),
\\qquad \\tau_{cap} \\sim \\mathrm{N}^+(0, 1),
```

normalised over the patches each day. `Q` is the sum-to-zero basis
([`sum_to_zero_basis`](@ref)), so the deviations sum to zero and every
patch has the same prior, with no reference patch. A shift shared by every
patch cancels in the normalisation, so the constraint removes only that
direction.
`A_p(t)` sums the patch's latent admissions into isolation, BVD and
background, over days `1, …, t`. It is the `admissions` matrix
`(n_patches × n)` of daily admissions, accumulated here.

Beds are allocated in response to cases, so the centre follows where the
model sends patients. The share moves over time through the centre alone,
at no extra parameter cost, and the deviations `δ_p` are static. The floor
`a_0` (`admission_floor`, one admission by default) keeps a patch with no
admissions yet from being given no capacity, so early shares sit near an
equal split.

The pooling scale `τ_cap` is the typical log-ratio between a patch's share
of beds and its share of admissions to date, before the deviations are
centred. Its half-normal prior with
scale 1 puts a two-fold departure well inside the prior and a seven-fold
one near its edge. The centre already carries the large gap between beds
and population, so the deviations left for the pool are modest.

The basis coordinates `y_cap` are drawn centred, on the scale `τ_cap`,
because the province bed and occupancy counts inform them. The data then
pin each deviation rather than `τ_cap`, and the non-centred
`τ_cap Q z` would tie `z` to `τ_cap` along a funnel. On the joint
posterior `log τ_cap` correlates at −0.96 with the log mean square of the
`z`. Both forms carry the same prior, so only the sampled coordinates
differ.

The cumulative admissions differ from the stock that splits the bed demand
in [`treatment_flow_model`](@ref). The stock counts
the patients still in a bed and falls as they leave. Cumulative admissions
never fall, and they remember where the response has been sent since the
start.

Returns `(; s, pooling_sd)`, with `s` an `(n_patches × n)` matrix whose
columns sum to one.
"""
@model function patch_capacity_share_model(
        admissions::AbstractMatrix{<:Real};
        admission_floor::Real = 1.0,
        pooling_sd_prior = truncated(Normal(0, 1); lower = 0),
        basis = sum_to_zero_basis(max(size(admissions, 1), 1))
    )
    np, n = size(admissions)
    if np <= 1
        return (; s = ones(Float64, max(np, 1), n), pooling_sd = 0.0)
    end
    admission_floor > 0 || error(
        "patch_capacity_share_model: admission_floor must be positive, " *
            "got $(admission_floor)."
    )
    τ_cap ~ pooling_sd_prior
    ## Each basis coordinate is drawn centred, on the scale `τ_cap`. `eps`
    ## floors the SD so a `τ_cap ≈ 0` draw stays a proper distribution.
    y_cap ~ product_distribution(
        fill(Normal(0, τ_cap + eps(typeof(float(τ_cap)))), np - 1)
    )
    dev = basis * y_cap
    s = _admission_centred_shares(admissions, dev, admission_floor)
    return (; s, pooling_sd = τ_cap)
end

"""
Per-patch shares of the national non-BVD background admissions, for the
province admission and occupancy splits in [`treatment_flow_model`](@ref).
Each patch's share on day `t` is its share `w_p` of the background suspects
([`background_split_model`](@ref)) moved by a log deviation with a static
level and a weekly random walk,

```math
W_p(t) \\propto w_p \\exp\\bigl(\\delta_p + \\eta_p(t)\\bigr),
\\qquad \\boldsymbol{\\delta} = Q \\mathbf{y},
\\qquad y_j \\sim \\mathrm{N}(0, \\tau_{bga}^2),
\\qquad \\boldsymbol{\\eta}(t_k) = \\sigma_{bga} Q \\sum_{i < k} \\mathbf{z}_i,
\\qquad z_{ij} \\sim \\mathrm{N}(0, 1),
```

normalised over the patches each day, with `τ_bga ~ N⁺(0, 0.5)` and
`σ_bga ~ N⁺(0, 0.2)`. `Q` is the sum-to-zero basis
([`sum_to_zero_basis`](@ref)) over the patches in `patches`, the ones that
print admissions, so neither the level nor the walk has a reference patch.
A patch that never prints admissions has no deviation, `δ_p = η_p = 0`.
The walk sits on knots every `week` days from the first to the last day in
`days`, the days the province admissions are printed, and is interpolated
linearly ([`interpolate_knots`](@ref)). With `paired = true`, `days` and
`patches` give one printed figure per entry, and each patch's walk starts
at zero on the last knot at or before its own first printed admission. It
is held flat before that knot and after the last one, so a patch's
deviation moves only from a week at most before its own printed admissions
begin, and its level `δ_p` is its deviation on that knot. With
`paired = false`, `patches` only names the printing patches and every walk
starts on the first knot. `τ_bga = σ_bga = 0` gives `W_p(t) = w_p`, a
time-constant share of the background suspects.

The background suspects are split by `w`, but who is admitted need not be.
A province's share of the admitted background differs from its share of
the suspects by its own admission propensity (its isolation beds, triage
and transport), and that changes as treatment centres open. With the share
held at `w`, any movement in a province's share of the printed admissions
that its BVD admissions do not explain has to come from the national ratio
of BVD to background admissions, which the national reproduction number
sets. The level and walk give that movement a province term of its own.

The deviations are the province admission propensities for non-BVD
suspects relative to the national one, so their prior is set by how far
those can differ before any data are seen. A province admitting half or
twice the national share of its background suspects is plausible, one
admitting a fifth or five times as many is not, since every province
isolates suspects under the same case definition and protocol. The level
scale `τ_bga ~ N⁺(0, 0.5)` puts most of its prior mass below 0.5, where
two SDs of a deviation is within 2.7-fold, and its median, 0.34, keeps two
SDs within twofold.

A province that never prints admissions has no data on its propensity, so
it is held at its background suspect share rather than given a deviation
that only the prior would set. Its share then moves only through the
normalisation, as the printing provinces' shares move, and the model nests
the constant share there exactly. Every sampled coordinate is a contrast
among the printing provinces, which their daily admissions pin, so the
level coordinates are drawn centred, on the scale `τ_bga`, as in
[`background_split_model`](@ref). That holds because each level sits on
the knot at or before its patch's first printed day, so the patch's
admissions in the week after that knot identify it, up to the one
interpolated step between the knot and the first printed day. The walk
innovations are drawn
non-centred, as in the other weekly walks. At `σ_bga = 0.2`, one SD of its
half-normal prior, a one-SD weekly step moves a province's share about
1.2-fold and twenty weeks drift it about 2.4-fold. At the prior median,
0.13, twenty weeks drift it about 1.8-fold.

Returns `(; W, level_sd, walk_sd)`, with `W` an `(n_patches × n)` matrix
whose columns sum to one.
"""
@model function background_admission_share_model(
        w::AbstractVector{<:Real}, n::Integer,
        days::AbstractVector{<:Integer};
        patches::AbstractVector{<:Integer} = eachindex(w),
        paired::Bool = false,
        week::Integer = 7,
        level_sd_prior = truncated(Normal(0, 0.5); lower = 0),
        walk_sd_prior = truncated(Normal(0, 0.2); lower = 0),
        basis = _embedded_sum_to_zero_basis(length(w), patches)
    )
    np = length(w)
    nb = size(basis, 2)
    if np <= 1 || isempty(days) || nb == 0
        return (;
            W = repeat(reshape(float.(w), :, 1), 1, n),
            level_sd = 0.0, walk_sd = 0.0,
        )
    end
    kd = knot_days(maximum(days); week, start = minimum(days))
    nk = length(kd)
    starts = paired ? _first_printed_knots(np, days, patches, kd) :
        ones(Int, np)
    τ_bga ~ level_sd_prior
    ## Each level coordinate is drawn centred, on the scale `τ_bga`. `eps`
    ## floors the SD so a `τ_bga ≈ 0` draw stays a proper distribution.
    y_bga ~ product_distribution(
        fill(Normal(0, τ_bga + eps(typeof(float(τ_bga)))), nb)
    )
    if nk > 1
        σ_bga ~ walk_sd_prior
        z_bga ~ filldist(Normal(0, 1), nb * (nk - 1))
        W = _background_admission_shares(
            w, basis, y_bga, σ_bga .* z_bga, kd, n, starts
        )
        return (; W, level_sd = τ_bga, walk_sd = σ_bga)
    end
    W = _background_admission_shares(
        w, basis, y_bga, zeros(eltype(y_bga), 0), kd, n, starts
    )
    return (; W, level_sd = τ_bga, walk_sd = zero(τ_bga))
end

## Per patch, the index of the last knot at or before its first printed
## admission, where its walk starts, with `days` and `patches` one printed
## figure per entry. A first day before the first knot starts on the first
## knot. A patch with no printed admission gets `1`, which is moot: its
## basis row is zero.
function _first_printed_knots(
        np::Integer, days::AbstractVector{<:Integer},
        patches::AbstractVector{<:Integer}, kd::AbstractVector{<:Integer}
    )
    length(patches) == length(days) || throw(
        ArgumentError(
            "_first_printed_knots: $(length(patches)) patches for " *
                "$(length(days)) days; paired entries must match."
        )
    )
    starts = ones(Int, np)
    first_day = fill(typemax(Int), np)
    for (d, p) in zip(days, patches)
        first_day[p] = min(first_day[p], Int(d))
    end
    for p in 1:np
        first_day[p] == typemax(Int) && continue
        starts[p] = max(searchsortedlast(kd, first_day[p]), 1)
    end
    return starts
end

## The sum-to-zero basis over the patches in `patches`, embedded in `np`
## rows, with zero rows for the other patches: `np × (m − 1)` for `m`
## distinct patches, `np × 0` for fewer than two.
function _embedded_sum_to_zero_basis(np::Integer, patches)
    obs = sort!(unique(Int.(patches)))
    m = length(obs)
    B = zeros(np, max(m - 1, 0))
    m > 1 && (B[obs, :] = sum_to_zero_basis(m))
    return B
end

## Daily background admission shares: column `t` is
## `W_p(t) ∝ w_p exp(δ_p + η_p(t))`, with `δ = Q y` and `η` the walk whose
## knot `k`, on day `kd[k]`, is `Q` times the sum of columns `starts[p]` to
## `k - 1` of `steps` (`(n_patches - 1) × (n_knots - 1)`, stored
## column-major), interpolated to the grid and flat outside the knots. So
## patch `p` sits at its level up to knot `starts[p]` and walks after it.
## Each column is normalised against its largest term, so a wide deviation
## cannot overflow.
function _background_admission_shares(
        w::AbstractVector{<:Real}, basis::AbstractMatrix{<:Real},
        y::AbstractVector{<:Real}, steps::AbstractVector{<:Real},
        kd::AbstractVector{<:Integer}, n::Integer,
        starts::AbstractVector{<:Integer}
    )
    np = length(w)
    nk = length(kd)
    T = promote_type(Float64, eltype(w), eltype(y), eltype(steps))
    level = basis * y
    moves = basis * reshape(steps, size(basis, 2), nk - 1)
    W = Matrix{T}(undef, np, n)
    @inbounds for p in 1:np
        knots = Vector{T}(undef, nk)
        knots[1] = level[p]
        for j in 2:nk
            knots[j] = j > starts[p] ? knots[j - 1] + moves[p, j - 1] :
                knots[j - 1]
        end
        dev = interpolate_knots(knots, kd, n)
        lw = log(w[p])
        for t in 1:n
            W[p, t] = lw + dev[t]
        end
    end
    @inbounds for t in 1:n
        peak = W[1, t]
        for p in 2:np
            peak = max(peak, W[p, t])
        end
        tot = zero(T)
        for p in 1:np
            W[p, t] = exp(W[p, t] - peak)
            tot += W[p, t]
        end
        for p in 1:np
            W[p, t] /= tot
        end
    end
    return W
end

## Daily simplex centred on cumulative admissions: column `t` is
## `s_p(t) ∝ (Σ_{u ≤ t} a_{p,u} + a0) exp(dev_p)`. Each column is normalised
## against its largest term, so a wide deviation cannot overflow.
function _admission_centred_shares(
        admissions::AbstractMatrix{<:Real}, dev::AbstractVector{<:Real},
        a0::Real
    )
    np, n = size(admissions)
    T = promote_type(Float64, eltype(admissions), eltype(dev), typeof(a0))
    cum = zeros(T, np)
    s = Matrix{T}(undef, np, n)
    @inbounds for t in 1:n
        peak = typemin(T)
        for p in 1:np
            cum[p] += admissions[p, t]
            s[p, t] = log(cum[p] + a0) + dev[p]
            peak = max(peak, s[p, t])
        end
        tot = zero(T)
        for p in 1:np
            s[p, t] = exp(s[p, t] - peak)
            tot += s[p, t]
        end
        for p in 1:np
            s[p, t] /= tot
        end
    end
    return s
end

"""
Recovery probability for the recovered-among-confirmed stream
([`recovered_model`](@ref)). The fraction of confirmed cases whose outcome
is recovery rather than death is the confirmed-case survival fraction, the
complement of the case-fatality ratio, so it is grounded on the model's
CFR rather than estimated from scratch. The confirmed cases are a slightly
different population from the one the CFR is defined over (they have been
laboratory-confirmed and brought into care), so the survival fraction is the
complement of the CFR adjusted on the log-odds scale by a sampled offset,

```math
p_\\text{recover} = \\operatorname{logistic}\\!\\bigl(
    \\operatorname{logit}(1 - \\mathrm{CFR}) + \\delta_\\text{rec}\\bigr),
```

with `δ_rec ~ Normal(0, 0.5)` centred at zero, so the default recovery
fraction is exactly `1 − CFR`. The offset keeps `p_recover` in `(0, 1)`
without a hard clamp. `p_recover` is partially confounded with the
confirmation-to-recovery delay for the count of recoveries observed by the
cut-off, since a long delay right-censors recoveries that have not yet
resolved, so the delay carries the timing and `p_recover` the eventual
survival fraction. Pass `offset_prior` to override. Returns
`(; p_recover, recovery_offset)`.
"""
@model function recovery_probability_model(
        CFR::Real;
        offset_prior = Normal(0.0, 0.5)
    )
    recovery_offset ~ offset_prior
    base = clamp(1 - CFR, eps(typeof(CFR)), one(CFR) - eps(typeof(CFR)))
    p_recover := logistic(logit(base) + recovery_offset)
    return (; p_recover, recovery_offset)
end

"""
Shared pooling SD `σ_bg` for the non-BVD background walk
([`background_walk_model`](@ref)). Sampled once at the composer level and
passed to the suspected-case background, whose level the suspected-death
background inherits, so one time-variation scale serves both streams. The prior is a half-normal of scale 0.3.

The background is degenerate with outbreak size, so the prior still
regularises rather than freeing the scale. A wide random effect would let
individual windows absorb arbitrary suspected counts and re-open the
posterior mode in which the background explains the majority of suspected
cases, and regularising `σ_bg` toward zero keeps the time variation a
perturbation of the informative scalar baselines.

The scale was 0.1, which the data have outgrown. With the daily
new-suspect series carried to the cut-off the posterior sits at 0.17 to
0.22, about twice that scale, and the walk mixes badly against a prior
pulling the other way. At 0.3 the same posterior sits below the scale, so
the data set the time variation rather than the prior. Returns
`(; σ_bg)`.
"""
@model function background_pooling_model(;
        pooling_prior = truncated(Normal(0.0, 0.3); lower = 0)
    )
    σ_bg ~ pooling_prior
    return (; σ_bg)
end

"""
Non-BVD background rate as a smooth weekly lognormal random walk over the
surveillance window. The log-rate follows a random walk on weekly knots
and is linearly interpolated to the daily grid, with the knot spacing of
the reproduction-number walk ([`rt_walk_model`](@ref)). The background is
a slow drift, so a knot per `week` carries the time variation with far
fewer innovations than a daily walk. The series is gated to zero before
the surveillance `onset`, since the non-BVD background does not exist
before surveillance began, and ramps in over the first `onset_ramp` days
of the window. With knot values
`\\log\\lambda` and knot days `d`,

```math
\\log \\lambda_d = \\log \\lambda_0 + \\sum_{s < d} \\epsilon_s,
\\qquad \\epsilon_s \\sim \\mathcal N(0, \\sigma_{rw}),
\\qquad \\lambda_t = 0 \\ \\text{for}\\ t < \\text{onset}.
```

`σ_rw` is the per-knot innovation SD on the log scale, passed in and shared
across the suspected-case and suspected-death streams via
[`background_pooling_model`](@ref). Its regularising prior keeps the
background a slow drift, which holds down the background/outbreak-size
degeneracy and keeps the series smooth, so a death background scaled from
it carries no steps.

The default is the centred form, each knot step drawn directly at
`Normal(0, σ_rw)`. The daily new-suspect series runs to the cut-off, so
the walk is strongly informed, and the non-centred form
`steps = σ_rw .* z` funnels, with `z` diverging as `σ_rw → 0` and
stretching NUTS trajectories. That funnel is what broke the joint fit
when the series resumed. The worst R-hat went to 1.6 with 5 bulk
effective samples, against 1.05 and 65 on the vintage before.

The funnel shows in the draws. Divergences concentrate at the small end
of `σ_rw`, at a median of 0.147 against 0.185 over all draws, and the
correlation between `σ_rw` and its own innovations doubles, mean absolute
0.159 to 0.323. The walk fails along its whole length rather than at its
newly informed tail. R-hat runs 1.11 to 1.60 across the knots, against
1.00 to 1.01 before, and the weakest mixing sits in the middle knots as
much as the last. Pass `centred = false` for the non-centred form, the
better choice when the walk is weakly informed and prior-dominated. Both
forms carry the same prior, a cumulative sum of `Normal(0, σ_rw)` steps,
so only the sampled coordinates differ.
[`pooled_dispersion_model`](@ref) carries the same switch for the same
reason.

Knots run only over the surveillance window `[onset, n]`, so the number
of innovations is small. `onset ≤ 1` runs it over the whole grid. Pass
`week` to change the knot spacing.

`λ_mu ~ truncated(Normal(0, 20); lower = 0)` is the scale the walk
multiplies, not the level over the window. The log-deviation is pinned to
zero on the first knot, so `λ_mu` anchors the window's start and the
innovations carry the series from there. The half-normal shrinks that
anchor toward zero, which stops the background out-explaining the outbreak
signal, and the scale is wide enough not to truncate the anchor the
suspected-case data support. Pass `baseline_prior` to override.

Returns `(; λ, λ_mu, σ_bg)` with `λ` the length-`n` daily series (zero
before `onset`).

With a `cutoff` before the grid end the fitted knots end at `cutoff` and
the walk continues past it on knots a week apart, with future steps drawn
at the same scale.
"""
@model function background_walk_model(
        n::Integer, σ_rw::Real;
        onset::Integer = 1, onset_ramp::Integer = 7, week::Integer = 7,
        baseline_prior = truncated(Normal(0.0, 20.0); lower = 0),
        centred::Bool = true,
        cutoff::Union{Nothing, Integer} = nothing
    )
    ## The fitted knots end at the cut-off. A grid running past it continues
    ## the walk on future knots a week apart, with steps `steps_future` (or
    ## `z_future` when non-centred).
    nc = something(cutoff, n)
    t0 = clamp(Int(onset), 1, nc)
    nw = n - t0 + 1
    ## Weekly knots over the window, linearly interpolated to the daily grid
    ## (see [`knot_days`](@ref) and [`interpolate_knots`](@ref)).
    days = knot_days(nc; week = week, start = t0)
    nb = length(days)
    ## Half-normal rather than lognormal. A log-scale level has a heavy right
    ## tail the background/outbreak-size degeneracy exploits to run away.
    λ_mu ~ baseline_prior
    m = max(nb - 1, 1)
    if centred
        ## Draw each knot step on its own scale. `eps` floors the SD so a
        ## `σ_rw ≈ 0` draw stays a proper distribution.
        steps ~ product_distribution(
            fill(Normal(0, σ_rw + eps(typeof(float(σ_rw)))), m)
        )
        walk_steps = steps[1:max(nb - 1, 0)]
    else
        z ~ product_distribution(fill(Normal(0, 1), m))
        walk_steps = σ_rw .* z[1:max(nb - 1, 0)]
    end
    ## Smooth multiplicative deviation, a cumulative log-deviation from the
    ## baseline, anchored there on the first knot. Interpolated to daily so a
    ## death background scaled from it is smooth.
    log_knots = vcat(zero(σ_rw), cumsum(walk_steps))
    if cutoff !== nothing && n > nc
        fdays = future_knot_days(nc, n - nc; week)
        nf = length(fdays)
        if centred
            steps_future ~ product_distribution(
                fill(Normal(0, σ_rw + eps(typeof(float(σ_rw)))), nf)
            )
            future_steps = steps_future
        else
            z_future ~ product_distribution(fill(Normal(0, 1), nf))
            future_steps = σ_rw .* z_future
        end
        log_knots = vcat(log_knots, log_knots[end] .+ cumsum(future_steps))
        days = vcat(days, fdays)
    end
    walk = interpolate_knots(log_knots, days, n)[t0:n]
    λ_window = λ_mu .* exp.(walk)
    ## Linear onset ramp `0 → 1` over the first `onset_ramp` days of the
    ## window, so the gated background grows in from zero rather than stepping
    ## straight to `λ_mu` at the surveillance boundary and putting a one-day
    ## jump into the suspected-death trajectory scaled from it.
    ## `onset_ramp ≤ 1` gives a hard onset.
    rr = clamp(Int(onset_ramp), 1, nc - t0 + 1)
    ramp = [min(i, rr) / rr for i in 1:nw]
    λ_window = ramp .* λ_window
    T = eltype(λ_window)
    λ = vcat(zeros(T, t0 - 1), λ_window)
    return (; λ, λ_mu, σ_bg = σ_rw)
end

"""
Confirmation-process sensitivity prior. `Beta(38, 2)` centres near a mean
of 0.95 with a tight spread. Confirmation runs on the altona RealStar
Filovirus Screen RT-PCR [rieger2016](@cite), which detects Bundibugyo
virus at 11–67 RNA copies per reaction. The Zaire-specific GeneXpert Ebola
assay does not reliably detect Bundibugyo
[cepheid_xpert_ebola_ifu, pinsky2015, semper2016](@cite). A single assay
draw is sensitive to about 0.85, but a suspect is confirmed or ruled out
through repeat control tests rather than one PCR, so the effective process
sensitivity is higher (two controls give about 0.98). Under the
severe-first backlog the first vintage's analysed batch is near-pure BVD
(`q ≈ 1`), so the v1 positivity ≈ `s` identifies the sensitivity from the
early data. Returns `(; s_test)`.
"""
@model function test_sensitivity_model(;
        sensitivity_prior = Beta(38.0, 2.0)
    )
    s_test ~ sensitivity_prior
    return (; s_test)
end

"""
PCR specificity prior for the Ebola assay. `Beta(60, 2)` has mean ≈ 0.97
and 95% interval ≈ 0.91–0.998, a high-but-imperfect specificity reflecting
that a small fraction of non-BVD specimens test positive (cross-reaction,
contamination, low-level false positives). Used by the composition-linked
confirmed-case positivity so the tested-positive probability is
`p = s · q + (1 − spec)(1 − q)` with `q` the tested BVD share. The
false-positive term `(1 − spec)(1 − q)` makes the confirmed counts respond
to the non-BVD share `1 − q`, so the laboratory data identify the
background `λ_bg` rather than only the BVD signal. Returns `(; spec)`.
"""
@model function test_specificity_model(; specificity_prior = Beta(60.0, 2.0))
    spec ~ specificity_prior
    return (; spec)
end

"""
Confirmed-positives overdispersion prior. The confirmed positives in each
laboratory window are scored as an overdispersed `BetaBinomial` of the
observed analysed denominator (see [`safe_betabinomial`](@ref) and
[`confirmed_cases_model`](@ref)). The per-window positivity `p_pos` is a
smooth curve that does not capture the day-to-day laboratory batching and
within-window positivity heterogeneity the confirmed counts carry, and a
plain `Binomial` on denominators of several hundred specimens gives
predictive intervals far too tight. The intra-window correlation
`ρ ∈ (0, 1)` inflates the window variance to
`n·p·(1 − p)·(1 + (n − 1)·ρ)`, with `ρ → 0` recovering the `Binomial`.
The default `Beta(1, 24)` (mean ≈ 0.04, 90% ≈ 0.002–0.12) is weakly
informative and shrinks toward the `Binomial` when the data support it. One
scalar is identified across the laboratory windows, so the confirmed
positives themselves set the spread. Returns `(; ρ)`.
"""
@model function confirmed_overdispersion_model(;
        overdispersion_prior = Beta(1.0, 24.0)
    )
    ρ ~ overdispersion_prior
    return (; ρ)
end

"""
Report-to-laboratory-confirmation (lab-turnaround) delay submodel. The
delay from a suspected case being reported to its specimen being
laboratory confirmed, discretised to a daily PMF over lags `0 … nmax`
by [`censored_delay_model`](@ref) so it convolves cleanly onto the
renewal onsets. The mean and SD carry weakly-informative priors centred
on a short turnaround with a heavy right tail allowing for specimen
shipment to a confirmatory lab. No per-sample outbreak data grounds this
delay, so the likelihood does not identify the turnaround mean or SD. The
priors are kept tight around the documented turnaround belief (mean
≈ 4.5 d, SD ≈ 4 d), since a wide prior on an unidentified nuisance delay
only makes the sampler wander it, dragging the confirmation PMFs convolved
from it. Returns `(; pmf, dist, mean, sd)`.
"""
@model function lab_delay_model(
        nmax::Integer = cdf_nmax(lognormal_meansd(4.5, 4.0));
        mean_prior = truncated(Normal(4.5, 1.0); lower = 1),
        sd_prior = truncated(Normal(4.0, 0.75); lower = 1)
    )
    d ~ to_submodel(censored_delay_model(nmax; mean_prior, sd_prior))
    return (; pmf = d.pmf, dist = d.dist, mean = d.mean, sd = d.sd)
end

"""
Severity-enrichment prior for the confirmed positivity in
[`confirmed_cases_model`](@ref). The per-window tested BVD share is the
suspect-pool composition `φ_v = (p_drc · BVD)_v / ((p_drc · BVD)_v +
λ_bg_v)` over each laboratory window, upsampled by a severity enrichment
that decays as testing widens:

```math
\\mathrm{logit}(q_v) = \\mathrm{logit}(\\varphi_v)
    + \\delta_0\\, e^{-c_v / \\text{decay}},
```

with `c_v` the cumulative analysed volume at window `v`, the testing clock.
The lab over-tests BVD early, since severe cases are triaged first and are
more likely BVD, and the enrichment `δ₀·e^{−c/decay}` relaxes toward zero as
testing widens, at which point the tested share equals the pool
composition. This ties positivity to the background `λ_bg`, so the
confirmed and positivity data identify the non-BVD background rather than
it being absorbed by a free per-window random effect.

`δ₀` is the early severity log-odds enrichment of BVD, lower-truncated at 0
because severity triage upsamples BVD, never down. The default
`truncated(Normal(1.5, 0.75); lower = 0)` is moderate and bounded, since
even severity-triaged testing cannot be near-pure BVD (other haemorrhagic
or severe febrile illness is also triaged). For a pool composition
`φ ≈ 0.4` the early tested share is `logistic(logit(0.4) + 1.5) ≈ 0.75`.
`decay_scale` is the relaxation timescale on the analysed-volume clock.
Pass `logodds_prior` / `decay_prior` to override. Used by
[`confirmed_cases_model`](@ref) in composition mode. Returns
`(; δ0, decay_scale)`.
"""
@model function severity_enrichment_model(;
        logodds_prior = truncated(Normal(1.5, 0.75); lower = 0),
        decay_prior = truncated(Normal(0.0, 200.0); lower = 0.0)
    )
    δ0 ~ logodds_prior
    decay_scale ~ decay_prior
    return (; δ0, decay_scale)
end

"""
Death testing fraction `τ_death`, the fallback for the death-only composer
([`confirmed_deaths_only_model`](@ref)), which has no case stream to set
the death testing volume from. It thins the suspected deaths to a death
"analysed" volume at the case testing rate, drawing `τ_death` from the same
prior as the case testing fraction (`Beta(5, 2)`, mean ≈ 0.71). The full
joint instead scales the modelled case analysed volume (see
[`confirmed_deaths_model`](@ref) and [`death_testing_scaling_model`](@ref))
and does not draw this submodel. Pass `fraction_prior` to override. Returns
`(; τ_death)`.
"""
@model function death_testing_fraction_model(; fraction_prior = Beta(5.0, 2.0))
    τ_death ~ fraction_prior
    return (; τ_death)
end

"""
Death testing-intensity scaling for the confirmed-death volume in the joint
([`confirmed_deaths_model`](@ref)). The death analysed volume is the
modelled case analysed volume carried at the per-day suspected
death-to-case ratio, times this scaling. That ratio already carries the
suspect-pool severity and the suspected-death level, so the scaling is the
per-suspect testing-intensity difference between deaths and living suspects
alone. No death-testing data grounds it, so it is a tight log-normal
centred on one (`LogNormal(0, 0.25)`, median 1, 90% ≈ 0.66–1.51). Deaths
are tested at the case intensity unless the confirmed-death counts pull the
scaling off one. Pass `scaling_prior` to override. Returns `(; scaling)`.
"""
@model function death_testing_scaling_model(;
        scaling_prior = LogNormal(0.0, 0.25)
    )
    scaling ~ scaling_prior
    return (; scaling)
end

"""
Specimens analysed per suspect sampled.

[`confirmed_cases_model`](@ref) scales the laboratory volume by this factor
as well as by `τ_test`. `τ_test` is a probability and the receipt kernel
conserves mass, so it alone bounds the modelled analysed volume below the
modelled suspect inflow. Specimens are not persons: a suspect can yield
several through repeat exclusion testing, and swabbed community deaths and
screened contacts enter the laboratory denominator without being counted
as suspects reported, so the ratio can exceed one.

`κ ~ LogNormal(0, 0.25)` has median 1 and a 90% range of about 0.66 to
1.51, matching [`death_testing_scaling_model`](@ref).
"""
@model function specimen_intensity_model(;
        intensity_prior = LogNormal(0.0, 0.25)
    )
    κ ~ intensity_prior
    return (; κ)
end

"""
Shared negative-binomial dispersion `k` for the passive-surveillance
streams (suspected deaths, reported cases and confirmed cases). Sampled on
the `1/sqrt(k)` scale with a weakly-informative half-normal prior
following the Stan prior-choice recommendations. Returns
`(; k, inv_sqrt_k)`.
"""
@model function surveillance_dispersion_model(;
        inv_sqrt_k_prior = truncated(Normal(0.6, 0.2); lower = 0)
    )
    inv_sqrt_k ~ inv_sqrt_k_prior
    k := 1.0 / (inv_sqrt_k^2 + eps(typeof(inv_sqrt_k)))
    return (; k, inv_sqrt_k)
end

"""
Partially-pooled negative-binomial dispersions for the `n_streams` count
streams in the joint model (suspected cases, suspected deaths, confirmed
cases, confirmed deaths, the treatment-centre stocks and the recovered).
The treatment-centre daily flows take a dispersion drawn about the stocks'
dispersion, `log(1/sqrt(k_flow)) ~ Normal(log(1/sqrt(k_iso)), log(3)/2)`,
a prior on the log ratio of the two overdispersion CVs set a priori (a
threefold ratio at two SDs) and reasoned in [`treatment_flow_model`](@ref).
Each stream draws
its own dispersion from a shared population, so heterogeneous streams (a
handful of deaths against hundreds of suspects against a daily laboratory
volume) do not share one global `k` that the dominant stream pulls around,
while the sparse streams still borrow strength through the common
hyper-parameters rather than going noisy on a fully independent draw.

The pooling is on the `log(1/sqrt(k))` scale, with a population mean
`μ_log`, a pooling SD `τ`, and per-stream deviations, and
`k_s = 1 / inv_sqrt_k_s^2`. The default is the centred form,
`log(1/sqrt(k))_s ~ Normal(μ_log, τ)` drawn directly. The
passive-surveillance streams are data-rich, so each stream's dispersion is
strongly informed and the non-centred form
`inv_sqrt_k_s = exp(μ_log + τ z_s)` funnels, with
`z_s = (log_isk_s − μ_log)/τ` diverging as `τ → 0` and stretching NUTS
trajectories. On the joint, centring removes that funnel: worst dispersion
bulk-ESS 102 → 156, divergences 5 → 2, and about 10% faster wall-clock at a
150×2 fit. Pass `centred = false` for the non-centred form, the better
choice when the streams are data-poor and prior-dominated. The population
mean is centred on the shared `1/sqrt(k)` prior of
[`surveillance_dispersion_model`](@ref) (`exp(μ_log)` near 0.6), and the
half-normal `τ` keeps the per-stream dispersions close unless the data pull
them apart. `τ = 0` collapses every stream to the population value, the
shared-`k` model. Returns `(; k, inv_sqrt_k, k_pop, μ_log, τ)` with `k` a
length-`n_streams` vector.
"""
@model function pooled_dispersion_model(
        n_streams::Integer;
        mean_prior = Normal(log(0.6), 0.33),
        sd_prior = truncated(Normal(0, 0.6); lower = 0),
        centred::Bool = true
    )
    μ_log ~ mean_prior
    τ ~ sd_prior
    m = max(n_streams, 1)
    if centred
        ## Draw each stream's `log(1/sqrt(k))` directly from the population.
        ## `eps` floors the SD so a `τ ≈ 0` draw stays a proper distribution.
        log_isk ~ product_distribution(
            fill(Normal(μ_log, τ + eps(typeof(τ))), m)
        )
        inv_sqrt_k = exp.(log_isk[1:n_streams])
    else
        z ~ product_distribution(fill(Normal(0, 1), m))
        inv_sqrt_k = exp.(μ_log .+ τ .* z[1:n_streams])
    end
    k = 1.0 ./ (inv_sqrt_k .^ 2 .+ eps(eltype(inv_sqrt_k)))
    k_pop = 1.0 / (exp(μ_log)^2 + eps(typeof(float(μ_log))))
    return (; k, inv_sqrt_k, k_pop, μ_log, τ)
end

"""
Independent ascertainment fractions for the DRC and Uganda surveillance
systems. The two countries run different systems, DRC passive community
surveillance and Uganda point-of-entry or hospital detection, so each
ascertainment fraction has its own logit-scale prior with no shared
parameter. An alternative to the composer-default
[`pooled_ascertainment_model`](@ref) for sensitivity analyses that do not
share strength between the two systems.

Both fractions default to a logit-Normal prior centred on a reporting
fraction of 0.75 with SD 0.6 (95% support roughly 0.48–0.91), reflecting
the active case-finding and contact tracing of a declared Ebola response
rather than baseline passive surveillance. Pass `drc_prior` /
`uganda_prior` to set the two systems' priors separately.
"""
@model function independent_ascertainment_model(;
        drc_prior = Normal(logit(0.75), 0.6),
        uganda_prior = Normal(logit(0.75), 0.6)
    )
    logit_p_drc ~ drc_prior
    logit_p_uganda ~ uganda_prior
    p_drc := logistic(logit_p_drc)
    p_uganda := logistic(logit_p_uganda)
    return (; logit_p_drc, logit_p_uganda, p_drc, p_uganda)
end

"""
Partially pooled ascertainment fractions for the DRC and Uganda
surveillance systems, sampled in non-centred form to avoid the funnel
geometry. Both logit-scale fractions share a hyperprior with mean `μ`
and pooling strength `τ`. Used by [`reported_cases_model`](@ref),
[`exports_model`](@ref) and [`exports_deaths_model`](@ref). This is the
composer default. The shared mean defaults to a reporting fraction of
0.75 (logit scale), reflecting the active case-finding of a declared
Ebola response. A lower ascertainment inflates the inferred infections
(and so the outbreak size `C_T`) for the same observed counts.
"""
@model function pooled_ascertainment_model(;
        mu_prior = Normal(logit(0.75), 1.0),
        tau_prior = truncated(Normal(0, 0.5); lower = 1.0e-4)
    )
    μ_logit ~ mu_prior
    τ_logit ~ tau_prior
    z_drc ~ Normal(0, 1)
    z_uganda ~ Normal(0, 1)
    logit_p_drc = μ_logit + τ_logit * z_drc
    logit_p_uganda = μ_logit + τ_logit * z_uganda
    p_drc := logistic(logit_p_drc)
    p_uganda := logistic(logit_p_uganda)
    return (; μ_logit, τ_logit, p_drc, p_uganda)
end

## --- Patch (multi-population) models -----------------------------------

"""
Reproduction numbers for the spatial patches ([`PROVINCE_NAMES`](@ref)):
a common national trend plus per-patch deviations that are free to vary in
space and in time, drawn from a multivariate-normal AR(1) process with a
learned cross-patch correlation.

```math
\\log R_{p,t} = \\mu(t) + \\delta_p(t), \\qquad
\\textstyle\\sum_p \\delta_p(t) = 0,
```

```math
\\boldsymbol{\\eta}_k = c\\, Q\\, A\\,
    \\mathbf{z}_k, \\qquad
\\mathbf{z}_k \\sim \\mathrm{N}(\\mathbf{0}, I_{n-1}), \\qquad
A A^\\top \\sim \\mathrm{Wishart}(\\nu, I_{n-1}),
```

for the innovation `η_k` of the deviations at each of the same weekly knots
as the national walk, linearly interpolated to the daily grid.

### A common trend, not independent walks

`μ(t)` is the national weekly-knot walk ([`rt_walk_model`](@ref)), kept
intact, so the national streams see exactly the `Rt` process the headline
model fits and it is the target the provinces pool toward. The provinces
are not equally observed: Ituri carries most of the laboratory positives
and the five smallest patches few. Shrinking toward a common trend lets the
sparse patches borrow strength from Ituri and deviate only where the data
insist. With `μ(t)` present the deviation covariance `Σ` is still
free, so the cross-patch correlation is learned rather than assumed.

### Sum-to-zero, not a reference patch

The deviations sum to zero at every knot, so no province is privileged.
Fixing `δ_1 ≡ 0` would also identify the model, but it forces the primary
patch to have no idiosyncratic deviation at all.

A sum-to-zero vector over `n` patches has `n - 1` free directions, so the
deviations are built on them directly. `Q` is the fixed orthonormal basis
of that subspace ([`sum_to_zero_basis`](@ref)) and each knot's innovation
is `c Q A z` with `z ~ N(0, I_{n-1})`. `A` is a lower-triangular Bartlett
factor ([`bartlett_factor`](@ref)): its diagonal `bartlett_diag[j] ~
Chi(ν - j + 1)` and its strictly lower entries `bartlett_lower ~ N(0, 1)`,
so `A Aᵀ ~ Wishart(ν, I)`, with `ν = n - 1`. `A` sets only the shape:
`c = σ_drift √((n - 1) / tr(A Aᵀ))`, so the innovation covariance
`c² Q A Aᵀ Qᵀ` has trace `σ_drift² (n - 1)` and `σ_drift ~
region_drift_sd_prior` sets its size. Together they are a full covariance
of the sum-to-zero vector with its `n (n - 1) / 2` free parameters, and
`σ_drift → 0` is reachable. The Wishart prior is invariant under rotations
of the basis, so the implied prior is the same for every patch and every
pair of patches whatever order the patches come in. The level at the first
knot is `Q A u_level √((n - 1) / tr(A Aᵀ))` with `u_level ~ N(0, σ_level²
I_{n-1})`, sharing the drift's shape at its own scale. The level is drawn
centred on `σ_level` because the province data pin it: drawn as `σ_level`
times a standard normal, the scale and the draw would trade off along a
curved ridge that the sampler crosses slowly. With the draws `z_k` as the
columns of `Z`, every knot's innovation comes from the one product
`c Q A Z`.

The per-patch innovation sds `σ_δ` and their `n × n` correlation `Ω` are
derived from the loading matrix ([`sum_to_zero_moments`](@ref)). The
correlations of a sum-to-zero vector are constrained: its entries cannot
all be positively correlated, and with equal sds each patch's correlations
with the others average `-1 / (n - 1)`. With three patches the three sds
determine the three correlations exactly, so whether the correlation is
needed is the same question as whether the sds differ. With more patches
the correlation carries information the sds do not.

### What the data can and cannot identify here

The composition of the confirmed cases identifies the contrast between
provinces. Sud-Kivu, Tshopo, Bas-Uele, Sud-Ubangi and Nord-Ubangi carry
little signal. Expect `Ω` to be largely prior-driven and those patches'
`Rt` to be pinned mostly by the deviation prior rather than by data, which
is why `Σ` is given a proper shrinkage prior rather than a flat one.

`σ_drift → 0`, and with it every `σ_δ`, recovers a common `Rt` shape shared by every
province, a fixed ratio between them. It is a special case of this model rather than an
assumption baked into it. `σ_δ` is therefore the headline spatial
diagnostic, and a posterior pushed away from zero is evidence that
provincial `Rt` trajectories are separating, which is what a response
concentrated on the Ituri epicentre would produce.

### Mean reversion, not a random walk

The deviations mean-revert to zero rather than random-walk. A random walk
has no mean, so a province that happens to sit above the national trend at
the last vintage is projected to stay above it for ever with the gap as
likely to widen as to close. That matters here because the per-province
vintages stop well before the cut-off. The knots therefore follow

```math
\\boldsymbol{\\delta}(t_k) = \\phi\\, \\boldsymbol{\\delta}(t_{k-1})
    + \\boldsymbol{\\eta}_k, \\qquad
\\phi = 2^{-\\text{week} / h},
```

with `h` the sampled half-life of a provincial divergence in days, so a
province with persistent divergence can still show one. The innovations
sum to zero at every knot and `φ` is one shared scalar, so the sum-to-zero
constraint survives exactly. A half-life far longer than the window
recovers the random walk.

Returns the Rt matrix `(n_patches × n)`, the national trend, the full
deviation trajectory `δ_patch` `(n_patches × n)`, the per-patch innovation
sds `σ_δ`, their correlation matrix `Ω` and the loading matrix
`drift_factor` `(n_patches × (n_patches - 1))` that maps standard-normal
draws to one knot's innovations.

With `forecast` a [`ForecastHorizon`](@ref) the national walk and the
deviations run past the cut-off `n` on knots a week apart, the deviations
with fresh standard-normal draws `z_drift_future` through the same loading,
and `Rt_matrix` covers the horizon.
"""
@model function patch_rt_model(
        n::Integer, n_patches::Integer,
        log_R0_base::Real;
        breakpoint::Union{Missing, Real} = missing,
        week::Integer = 7,
        rt_start::Integer = 1,
        rt_walk_start::Integer = rt_start,
        rt = rt_walk_model,
        region_sd_prior = truncated(Normal(0, 0.15); lower = 0),
        region_drift_sd_prior = truncated(Normal(0, 0.05); lower = 0),
        region_halflife_prior = LogNormal(log(42), 0.6),
        region_offset_prior = Normal(0, 1),
        basis = sum_to_zero_basis(n_patches),
        forecast::Union{Nothing, ForecastHorizon} = nothing
    )
    ## Common national trend, the single-patch walk unchanged.
    ## `rt_walk_start` maps to `rt_start` in the inner model, matching the
    ## convention in [`infection_model`](@ref). Attached prefixed (no
    ## `false`), so the walk's parameters reach the chain as
    ## `rt_state.sigma_rw`, `rt_state.log_R0`, `rt_state.log_Rt_knots` and
    ## `rt_state.intervention_effect`, the names the analysis and sensitivity
    ## pages read. Attaching it unprefixed surfaces them bare and fails at
    ## render time on a KeyError.
    fkw = forecast === nothing ? (;) : (; forecast)
    rt_state ~ to_submodel(
        rt(n, log_R0_base; breakpoint, rt_start = rt_walk_start, fkw...)
    )
    Rt_national = rt_state.Rt
    ## The deviations live on the same weekly knots as the national walk, so
    ## both processes are described at the same resolution.
    days = knot_days(n; week, start = rt_walk_start)
    nb = length(days)
    ## Grid length, past the cut-off when forecasting.
    ng = length(Rt_national)
    ## Single patch. The deviations are sum-to-zero across the patches, so
    ## with one patch delta is identically zero and the patch Rt is the
    ## national walk. Sampling the deviation machinery would then add
    ## prior-only dimensions the likelihood never touches, so it is skipped
    ## entirely and `n_patches = 1` collapses this model exactly onto the
    ## single-population one.
    if n_patches == 1
        Tp1 = eltype(Rt_national)
        δ_patch1 = zeros(Tp1, 1, ng)
        Rt_matrix1 = zeros(Tp1, 1, ng)
        @inbounds for t in 1:ng
            Rt_matrix1[1, t] = Rt_national[t]
        end
        return (;
            Rt_matrix = Rt_matrix1, Rt_national,
            δ_patch = δ_patch1, δ_knots = zeros(Tp1, 1, nb),
            σ_level = zero(Tp1), σ_δ = zeros(Tp1, 1),
            Ω = ones(Tp1, 1, 1), drift_factor = zeros(Tp1, 1, 0),
            δ_halflife = zero(Tp1),
            sigma_rw = rt_state.sigma_rw,
            log_R0 = rt_state.log_R0,
            intervention_effect = rt_state.intervention_effect,
        )
    end
    ## Mean reversion. The deviations are an AR(1) toward zero on the knots,
    ## parameterised by the half-life of a provincial divergence in days,
    ## which is the elicitable quantity. The per-knot retention is
    ## `phi = 2^(-week / halflife)`, so a half-life far longer than the
    ## window recovers the random walk and a short one pulls each province
    ## back to the national trend between knots. One half-life is shared
    ## across provinces, not one each: the retention multiplies the whole
    ## deviation vector, and a sum-to-zero vector scaled by a scalar still
    ## sums to zero.
    σ_level ~ region_sd_prior
    δ_halflife ~ region_halflife_prior
    φ = exp2(-week / δ_halflife)
    ## Loading matrices from the `n_patches - 1` sum-to-zero directions to
    ## the patches: a Bartlett factor of a Wishart covariance on the
    ## directions, whose prior treats every patch alike, gives the shape.
    ## The factor is rescaled to trace `n_patches - 1`, so `σ_drift` alone
    ## sets the size of the innovations and can shrink them to zero. With
    ## two patches there is one direction and no lower entry to draw.
    nd = n_patches - 1
    σ_drift ~ region_drift_sd_prior
    bartlett_diag ~ product_distribution([Chi(nd - j + 1) for j in 1:nd])
    if nd > 1
        bartlett_lower ~ product_distribution(
            fill(Normal(0, 1), nd * (nd - 1) ÷ 2)
        )
    else
        bartlett_lower = Float64[]
    end
    A = bartlett_factor(bartlett_diag, bartlett_lower)
    shape_scale = sqrt(nd / sum(abs2, A))
    F_drift = sum_to_zero_factor(basis, σ_drift * shape_scale, A)
    F_level = sum_to_zero_factor(basis, shape_scale, A)
    ## The level is drawn on the `n_patches - 1` directions at its own
    ## scale, centred: the province data pin the first knot, and a
    ## standard-normal draw times `σ_level` would leave the two on a curved
    ## ridge. Each later knot's innovation is a standard-normal draw.
    u_level ~ product_distribution(fill(Normal(0, σ_level), nd))
    z_drift ~ product_distribution(
        fill(region_offset_prior, max(nd * (nb - 1), 1))
    )
    ## One innovation column per knot after the first.
    Z = nb > 1 ? reshape(z_drift, nd, nb - 1) : zeros(eltype(z_drift), nd, 0)
    δ_knots = sum_to_zero_knots(F_level, F_drift, u_level, Z, φ)
    ## Interpolate each patch's deviation to the daily grid and build Rt.
    ## Past the cut-off the deviations carry on reverting on knots a week
    ## apart, with fresh standard-normal draws `z_drift_future` through the
    ## same fitted loading, so the future innovations keep the fitted
    ## sum-to-zero correlation. The fitted knots are kept as they are.
    if forecast !== nothing
        fdays = future_knot_days(n, horizon_days(forecast); week)
        nf = length(fdays)
        z_drift_future ~ product_distribution(
            fill(region_offset_prior, nd * nf)
        )
        knots_all = hcat(
            δ_knots,
            sum_to_zero_ar1(
                δ_knots[:, nb], F_drift, reshape(z_drift_future, nd, nf), φ
            )
        )
        days_all = vcat(days, fdays)
    else
        knots_all = δ_knots
        days_all = days
    end
    Rt_matrix = patch_rt_matrix(Rt_national, knots_all, days_all)
    δ_patch = _detached(_daily_deviations, δ_knots, days, n)
    drift_moments = _detached(sum_to_zero_moments, F_drift)
    σ_δ = drift_moments.sd
    Ω = drift_moments.cor
    return (;
        Rt_matrix, Rt_national, δ_patch, δ_knots,
        σ_level, σ_δ, Ω, drift_factor = F_drift, δ_halflife,
        sigma_rw = rt_state.sigma_rw, log_R0 = rt_state.log_R0,
        intervention_effect = rt_state.intervention_effect,
    )
end

## Each patch's knot deviations (rows of `δ_knots`) interpolated to the
## daily grid.
function _daily_deviations(δ_knots::AbstractMatrix, days, n::Integer)
    δ = zeros(eltype(δ_knots), size(δ_knots, 1), n)
    for p in axes(δ_knots, 1)
        δ[p, :] = interpolate_knots(view(δ_knots, p, :), days, n)
    end
    return δ
end

## A correlation from a draw on `(0, 1)`, so a Beta prior on `(ρ + 1) / 2`
## is a prior on `ρ ∈ (−1, 1)`.
_unit_to_correlation(x) = 2 * x - 1

"""
Multi-patch latent infection process. Runs a renewal equation per spatial
patch with a shared generation interval, a shared incubation period, and
an optional between-patch importation kernel.

### Structure

Each patch's reproduction number comes from [`patch_rt_model`](@ref).
Importation moves a share of each day's infections between patches on the
same day, as set out in [`patch_infections`](@ref).
Each patch depletes its own pool of `populations[p]` residents.
The default is each patch's 2019 INS resident population
([`PROVINCE_POPULATIONS`](@ref)), or their sum for a single patch.

### Importation

The default `importation_kernel` is the gravity kernel of
[`province_importation_kernel`](@ref), a fixed weighting by destination
population, so the provinces are coupled and the intensity `ε` is sampled.
There is no mobility or origin-destination data for this outbreak, so the
kernel is a structural assumption, and `ε` is weakly identified against the
secondary-patch seeds, since both raise a secondary province's early
incidence. Read `ε` as the scale of coupling the data will tolerate rather
than as a measured flow.

Gravity is the prior mean of the flows. The log flows `log K + W` have a
multivariate normal prior with mean `log K` and covariance
`σ_dest² C_dest + σ_flow² R(ρ_flow)`, a destination effect correlated
`ρ_od` with each province's origin deviation plus a double-centred flow
term with reciprocity correlation `ρ_flow`
([`importation_flow_factor`](@ref)). The deviation `W` is drawn
non-centred and is the data's departure from gravity. Each origin's column
is rescaled to its gravity total ([`destination_weighted_kernel`](@ref)),
so `W` moves where an origin's exports land and not how many it sends.

Passing an all-zero kernel uncouples the provinces. `ε` is then not
sampled, since against a zero kernel it would be a dimension the likelihood
never touches, and each secondary patch is explained by its own seed and
its own `R_t`.

### Seeding

The outbreak is assumed to have begun in Ituri, so the primary patch carries
the whole cryptic seed, growing at the sampled molecular-clock rate `r` over
the cryptic window to reach `seed_at_renewal_start(C_T)` at the renewal
start. The
secondary patches start empty and are seeded by importation from it, so a
province's arrival is a consequence of the kernel and of `ε` rather than a
parameter. The first-appearance dates carry real information about how fast
the outbreak spread between provinces, and a free seed fraction per
province would absorb exactly that, since both a larger seed and a stronger
coupling raise a secondary province's early incidence.

An all-zero kernel leaves a secondary patch no route to infections at all,
so the uncoupled path keeps the sampled fractions (`seed_fraction_prior`, a
`LogNormal` on the fraction of the primary seed). They partition the
national cryptic seed rather than adding to it, so the growth submodel's
`C_T` stays the national daily incidence at the renewal start and
comparable across any patch count.

### Returns

The per-patch state, plus the national aggregates the observation models
and the headline summaries consume: `infections_total`, `cumulative_total`,
and `C_T` (the national cut-off cumulative). `R_T`, `r`, `T` and
`doubling_time` mirror [`infection_model`](@ref) so a patch chain carries
the same headline quantities as a single-patch one. `R_T` is the
incidence-weighted aggregate reproduction number at the cut-off, obtained
by inverting the renewal equation on the summed infections
([`implied_national_Rt_at`](@ref)) on the cut-off day alone.
`importation_matrix` is the daily infections each province received from
the others, which is what the imports figure on the analysis page draws.

With `forecast` a [`ForecastHorizon`](@ref) the reproduction numbers, the
importation intensities and the renewal run past the cut-off `n`, and every
daily matrix covers the horizon. The cut-off quantities stay at day `n`.
"""
@model function patch_infection_model(
        n::Integer, n_patches::Integer;
        breakpoint::Union{Missing, Real} = missing,
        rt_start::Integer = 1,
        rt_walk_start::Integer = rt_start,
        rt = patch_rt_model,
        gi = generation_interval_model,
        growth = exponential_growth_model,
        gi_nmax::Integer = cdf_nmax(Gamma(2.71, 5.65)),
        importation_kernel::AbstractMatrix = province_importation_kernel(
            PROVINCE_POPULATIONS[1:min(n_patches, end)]
        ),
        importation_epsilon_prior = Beta(1, 100),
        importation_sd_prior = truncated(Normal(0, 0.5); lower = 0),
        importation_effect_prior = Normal(0, 0.5),
        importation_destination_sd_prior = truncated(Normal(0, 1); lower = 0),
        importation_flow_sd_prior = truncated(Normal(0, 0.5); lower = 0),
        importation_correlation_prior = Beta(2, 2),
        seed_fraction_prior = LogNormal(log(0.05), 1.0),
        basis = sum_to_zero_basis(n_patches),
        flow_basis = flow_pair_basis(n_patches),
        incubation = (nmax) -> censored_delay_model(
            nmax;
            mean_prior = truncated(Normal(6.3, 0.54); lower = 1),
            sd_prior = truncated(Normal(3.5, 0.8); lower = 1)
        ),
        incubation_nmax::Integer = cdf_nmax(lognormal_meansd(6.3, 3.5)),
        populations::AbstractVector{<:Real} = n_patches == 1 ?
            [float(sum(PROVINCE_POPULATIONS))] :
            float.(PROVINCE_POPULATIONS[1:n_patches]),
        forecast::Union{Nothing, ForecastHorizon} = nothing
    )
    ## Grid length, past the cut-off `n` when forecasting.
    ng = n + horizon_days(forecast)
    fkw = forecast === nothing ? (;) : (; forecast)
    ## 1. Shared generation interval.
    gi_state ~ to_submodel(gi(gi_nmax))
    g = gi_state.g
    ## 2. One growth source, as in [`infection_model`](@ref). The prior is on
    ##    the cryptic growth rate `r`, and the established `R0` (the walk
    ##    base) is derived forward from it through Euler-Lotka.
    growth_state ~ to_submodel(growth(g))
    r_clock = growth_state.r
    R0 = r_to_R0(r_clock, g)
    ## 3. Per-patch Rt: national trend plus per-patch deviations.
    rt_state ~ to_submodel(
        rt(
            n, n_patches, log(R0);
            breakpoint, rt_start, rt_walk_start, fkw...
        ), false
    )
    Rt_matrix = rt_state.Rt_matrix
    δ_patch = rt_state.δ_patch
    ## 4. Per-patch seeds. The primary patch takes the cryptic exponential.
    ##    Each secondary patch takes a fraction of that seed, which is the
    ##    scale the data speak to. With importation off the relative seed
    ##    sets the level of the provincial case split, leaving `δ_p` to be
    ##    identified by its time trend. An absolute seed prior pinned far
    ##    below the primary's `C_T` would force `δ_p` to absorb the whole
    ##    level difference, making the reported provincial Rt gap an artefact
    ##    of the seed prior.
    renewal_start = clamp(rt_start, 1, n)
    τ_obs = n - renewal_start
    seed0_total = seed_at_renewal_start(growth_state.C_T)
    ## The outbreak is assumed to have begun in Ituri, so the primary patch
    ## takes the whole cryptic seed and the others are seeded by importation
    ## from it. An
    ## all-zero kernel leaves a secondary patch no route to infections at
    ## all, so the uncoupled path keeps the sampled fractions. With one patch
    ## there is nothing to seed and the fraction would be a prior-only
    ## dimension either way.
    coupled = any(!iszero, importation_kernel)
    if n_patches > 1 && !coupled
        seed_fraction ~ product_distribution(
            fill(seed_fraction_prior, n_patches - 1)
        )
    else
        seed_fraction = Float64[]
    end
    Tp = promote_type(
        eltype(Rt_matrix), eltype(g), typeof(float(r_clock)),
        eltype(seed_fraction), typeof(float(seed0_total))
    )
    ## The fractions partition the national cryptic seed, they do not add to
    ## it. `growth_state.C_T` is `exp(r·m·G)` and the `m` prior is
    ## elicited as a national quantity, so it is the national daily
    ## incidence at the renewal start.
    ## Dividing through by `(1 + Σf)` keeps the national seed at `C_T` for any
    ## number of patches, so `C_T` stays comparable across `n_patches` and the
    ## genetic prior keeps its meaning.
    seed_shares = zeros(Tp, n_patches)
    if isempty(seed_fraction)
        seed_shares[1] = one(Tp)
    else
        seed_denom = one(Tp) + sum(seed_fraction)
        seed_shares[1] = one(Tp) / seed_denom
        @inbounds for p in 2:n_patches
            seed_shares[p] = seed_fraction[p - 1] / seed_denom
        end
    end
    seeds_matrix = zeros(Tp, n_patches, renewal_start)
    @inbounds for p in 1:n_patches
        ## A scaled copy of the same cryptic curve: each province is a share
        ## of one epidemic, so it grows at the same clock rate `r` over the
        ## cryptic window.
        s_p = seed_infections(
            seed_shares[p] * seed0_total, r_clock, renewal_start
        )
        for j in 1:renewal_start
            seeds_matrix[p, j] = s_p[j]
        end
    end
    ## 5. Importation intensity: one level per origin, partially pooled, and
    ##    a common change at detection on the ramp the reproduction number
    ##    already uses. Only sampled when the kernel couples the patches,
    ##    since against an all-zero kernel it would be a prior-only dimension.
    ##    Per origin because the provinces do not export alike and the kernel
    ##    only carries size and distance. Pooled because the small provinces
    ##    export too little for their own level to be identified, so
    ##    `σ_ε → 0` recovers one shared intensity and a province the data say
    ##    nothing about sits at the pooled mean. The deviations sum to zero,
    ##    so `ε_bar` stays the overall level. They are drawn on the
    ##    `n_patches - 1` sum-to-zero directions ([`sum_to_zero_basis`](@ref)),
    ##    which gives the distribution of `n_patches` independent
    ##    `N(0, σ_ε²)` draws with their mean subtracted, with no direction
    ##    the likelihood cannot see. Time-varying because the
    ##    outbreak being known changes movement, and the provinces that arrive
    ##    either side of the breakpoint are what separates `β_ε`.
    ε_matrix = zeros(Tp, n_patches, ng)
    if coupled
        ε_bar ~ importation_epsilon_prior
        σ_ε ~ importation_sd_prior
        z_ε ~ product_distribution(fill(Normal(0, 1), n_patches - 1))
        β_ε ~ importation_effect_prior
        log_ε_dev = sum_to_zero(sum_to_zero_factor(basis, σ_ε), z_ε)
        ramp = sigmoid_ramp(ng, breakpoint)
        ## The prior sits four orders of magnitude below the cap at one, so
        ## the cap binds only in the far tail.
        ε_matrix = importation_epsilon_matrix(ε_bar, log_ε_dev, β_ε, ramp)
        importation_epsilon := ε_bar
        importation_epsilon_sd := σ_ε
        importation_epsilon_effect := β_ε
        importation_epsilon_patch := ε_matrix[:, n]
        ## The log flows `log K + W` have a multivariate normal prior whose
        ## mean is the log gravity kernel, so gravity is the prior and `W` is
        ## the data's departure from it. `W = L ζ` is non-centred on the
        ## factor `L` of [`importation_flow_factor`](@ref), with `Σ = L Lᵀ`
        ## the sum of a destination effect and a flow term.
        ##
        ## The destination draws correlate `ρ_od` with each province's origin
        ## deviation and stay standard normal.
        σ_dest ~ importation_destination_sd_prior
        z_dest ~ product_distribution(fill(Normal(0, 1), n_patches - 1))
        ρ_od_unit ~ importation_correlation_prior
        ρ_od = _unit_to_correlation(ρ_od_unit)
        z_od = ρ_od .* z_ε .+ sqrt(1 - ρ_od^2) .* z_dest
        dest_dev = sum_to_zero(sum_to_zero_factor(basis, σ_dest), z_od)
        ## The flow term's correlation matrix gives each flow correlation
        ## `ρ_flow` with its reverse.
        n_sym = size(flow_basis.symmetric, 2)
        n_flow = n_sym + size(flow_basis.antisymmetric, 2)
        if n_flow > 0
            σ_flow ~ importation_flow_sd_prior
            z_flow ~ product_distribution(fill(Normal(0, 1), n_flow))
            if n_sym > 0
                ρ_flow_unit ~ importation_correlation_prior
                ρ_flow = _unit_to_correlation(ρ_flow_unit)
            else
                ρ_flow = -one(Tp)
            end
            flow_sd = σ_flow
            ## A copy, as Enzyme cannot differentiate `vcat` of a view.
            ζ = vcat(z_od, collect(z_flow))
            importation_flow_sd := σ_flow
            importation_reciprocity := ρ_flow
        else
            flow_sd = zero(Tp)
            ρ_flow = -one(Tp)
            ζ = z_od
        end
        L_flow = importation_flow_factor(
            basis, flow_basis, σ_dest, flow_sd, ρ_flow
        )
        log_weight = reshape(L_flow * ζ, n_patches, n_patches)
        weighted = destination_weighted_kernel(importation_kernel, log_weight)
        importation_destination_sd := σ_dest
        importation_destination_effect := dest_dev
        importation_origin_destination_correlation := ρ_od
        importation_flow_effect := vec(log_weight)
    end
    ## 6. Multi-patch renewal. Each province runs its own renewal at its own
    ##    reproduction number and the national trajectory is their sum. There
    ##    is no separate national process and nothing rescales the patches to
    ##    match one. `mu(t)` is a central trend the provinces pool toward, and
    ##    the reproduction number the country actually ran at is read back off
    ##    the summed infections in step 9.
    renewal_state = patch_infections(
        Rt_matrix, g, seeds_matrix, coupled ? weighted : importation_kernel,
        ε_matrix, populations
    )
    infections_matrix = renewal_state.infections
    importation_matrix = renewal_state.importation
    ## 7. National totals and headline quantities, which the fit reports and
    ##    no likelihood reads.
    headlines = _detached(_patch_headlines, infections_matrix, g, n)
    ## 8. Per-patch onsets through the shared incubation PMF.
    inc_state ~ to_submodel(incubation(incubation_nmax))
    onsets_matrix = convolve_delay(infections_matrix, inc_state.pmf)
    ## 9. Headline quantities, mirroring [`infection_model`](@ref) so a
    ##    patch chain summarises exactly like a single-patch one.
    T_total = growth_state.T + τ_obs
    return (;
        infections_matrix, onsets_matrix,
        Rt_matrix, importation_matrix,
        δ_patch, δ_knots = rt_state.δ_knots,
        σ_level = rt_state.σ_level,
        σ_δ = rt_state.σ_δ,
        δ_halflife = rt_state.δ_halflife,
        Ω = rt_state.Ω,
        Rt_national = rt_state.Rt_national,
        g, R0, r0 = r_clock,
        m = growth_state.m, τ = growth_state.τ,
        T = T_total,
        seed_at_renewal_start = seed0_total, seed_fraction,
        incubation_pmf = inc_state.pmf, populations,
        headlines...,
    )
end

"""
National totals and headline quantities of [`patch_infection_model`](@ref),
read off the per-patch infections.

`infections_total` and `cumulative_total` sum the patches, `C_T_patch` is
each patch's cumulative at the cut-off and `C_T` the national one. `R_T`
inverts the renewal equation on the summed infections on the cut-off day
([`implied_national_Rt_at`](@ref)). With `I_{p,t} = R_{p,t} · force_{p,t}`
that gives `Σ_p R_{p,t} force_{p,t} / Σ_p force_{p,t}`, the
incidence-weighted mean of the patch `Rt`s and the `Rt` that reproduces
the national trajectory. Read off the depleted infections, it is net of
depletion. `r`, `doubling_time` and `seeding_age` follow from it as in
[`infection_model`](@ref).
"""
function _patch_headlines(infections_matrix::AbstractMatrix, g, n::Integer)
    infections_total = vec(sum(infections_matrix; dims = 1))
    cumulative_total = cumsum(infections_total)
    ## Past the cut-off when forecasting, so the fitted quantities read the
    ## grid up to the cut-off `n`.
    C_T_patch = vec(sum(view(infections_matrix, :, 1:n); dims = 2))
    R_T = implied_national_Rt_at(infections_total, g, n)
    r = euler_lotka_r(R_T, g)
    return (;
        infections_total, cumulative_total, C_T_patch,
        C_T = cumulative_total[n], R_T, r, doubling_time = doubling_time(r),
        seeding_age = seeding_age(upto(cumulative_total, n), n),
    )
end

"""
Relative export propensity of each province into Uganda, partially pooled.

Ituri is the reference, at one, because the traveller volume and the source
population [`exports_model`](@ref) carries are Ituri's, the point-of-entry
counts having been collected there. Every other province is measured
against it, as the chance that one of its infections is detected crossing
into Uganda relative to one of Ituri's.

The secondary weights are drawn from a common log-normal whose location and
spread are both sampled, so they pool toward each other rather than toward
a fixed number, and `tau -> 0` makes them one shared weight. The default
location prior has a median of 15% of Ituri's propensity with a 90%
interval of roughly 3% to 80%.

### What the data can say

Very little, and that is the point of reporting it. Four events reach these
streams over the whole window, three exported cases and one exported death,
and the weights enter only through the summed exporting infections. Expect
the posterior to track the prior. Read it as what the model assumes rather
than as an estimate, and read the difference it makes to the provincial
incidence split rather than the weight itself.

Returns `(; weights, pooling_sd, location)`, with `weights[1] = 1`.
"""
@model function province_export_pressure_model(
        n_patches::Integer;
        location_prior = Normal(log(0.15), 1.0),
        pooling_sd_prior = truncated(Normal(0, 0.5); lower = 0),
        offset_prior = Normal(0, 1)
    )
    ## One province has nothing to pool with and no secondary weight to
    ## sample, so only the reference weight is returned.
    if n_patches <= 1
        return (;
            weights = ones(Float64, max(n_patches, 1)),
            pooling_sd = 0.0, location = 0.0,
        )
    end
    μ_w ~ location_prior
    τ_w ~ pooling_sd_prior
    z_w ~ product_distribution(fill(offset_prior, n_patches - 1))
    Tw = promote_type(typeof(float(μ_w)), typeof(float(τ_w)), eltype(z_w))
    weights = ones(Tw, n_patches)
    @inbounds for p in 2:n_patches
        weights[p] = exp(μ_w + τ_w * z_w[p - 1])
    end
    return (; weights, pooling_sd = τ_w, location = μ_w)
end

"""
Partially pooled split of the non-BVD suspected-case background across the
patches. The national background walk `bg_daily`
([`reported_cases_model`](@ref)) counts suspects who are not BVD cases and
carries no province, so the patch model needs a share of it per patch to
build a per-patch suspect pipeline for the laboratory and isolation
streams. Each share is the patch's population share moved by a pooled log
deviation,

```math
w_p \\propto \\frac{N_p}{\\sum_q N_q} \\exp(\\delta_p),
\\qquad \\boldsymbol{\\delta} = Q \\mathbf{y},
\\qquad y_j \\sim \\mathrm{N}(0, \\tau_{bg}^2),
```

normalised to sum to one. `Q` is the sum-to-zero basis
([`sum_to_zero_basis`](@ref)), so the `n_patches - 1` free deviations leave
the simplex no redundant direction and every patch has the same prior, with
no reference patch. `τ_bg → 0` recovers the population split. The per-province
analysed-specimen composition in [`bvd_joint`](@ref) identifies the shares,
since the background dominates the specimens analysed where positivity is
low.

The basis coordinates `y_bg` are drawn centred, on the scale `τ_bg`,
because that composition informs them. The data then pin each deviation
rather than `τ_bg`, and the non-centred `τ_bg Q z` would tie `z` to `τ_bg`
along a funnel. On the joint posterior `log τ_bg` correlates at −0.93 with
the log mean square of the `z`. Both forms carry the same prior, so only
the sampled coordinates differ.

With one patch the whole background belongs to it and nothing is sampled.

Returns `(; w, pooling_sd)`.
"""
@model function background_split_model(
        n_patches::Integer;
        populations::AbstractVector{<:Real} = PROVINCE_POPULATIONS[
            1:min(
                n_patches, end
            ),
        ],
        pooling_sd_prior = truncated(Normal(0, 1.5); lower = 0),
        basis = sum_to_zero_basis(max(n_patches, 1))
    )
    if n_patches <= 1
        return (; w = ones(Float64, max(n_patches, 1)), pooling_sd = 0.0)
    end
    length(populations) == n_patches || error(
        "background_split_model: $(length(populations)) populations for " *
            "$(n_patches) patches."
    )
    τ_bg ~ pooling_sd_prior
    ## Each basis coordinate is drawn centred, on the scale `τ_bg`. `eps`
    ## floors the SD so a `τ_bg ≈ 0` draw stays a proper distribution.
    y_bg ~ product_distribution(
        fill(Normal(0, τ_bg + eps(typeof(float(τ_bg)))), n_patches - 1)
    )
    dev = basis * y_bg
    total_pop = sum(populations)
    log_w = log.(populations ./ total_pop) .+ dev
    ## Softmax against the largest term, so a wide deviation cannot
    ## overflow.
    peak = maximum(log_w)
    w = exp.(log_w .- peak)
    w ./= sum(w)
    return (; w, pooling_sd = τ_bg)
end

"""
Per-patch probability that a BVD onset is detected as a suspected case,
partially pooled about the DRC ascertainment `centre` on the logit scale,

```math
\\mathrm{logit}\\, p_p = \\mathrm{logit}\\, p_{\\text{DRC}}
    + \\tau (Q \\mathbf{z})_p,
\\qquad \\mathbf{z} \\sim \\mathrm{N}(\\mathbf{0}, I_{n-1}),
```

with `Q` the sum-to-zero basis ([`sum_to_zero_basis`](@ref)), so the
contrast has no reference patch and each `p_p` lies in (0, 1) for any draw.
`τ = 0` gives every patch the national probability. [`bvd_joint`](@ref)
builds the national BVD suspected cases as the sum over the patches of
`p_p` times the patch's onsets through the onset-to-report delay.

A logit shift `s` moves the log probability by about `(1 - p) s`. At the
prior centre of 0.75 the default spread of 0.5 is therefore about 0.125
on the log scale, so a typical province detects within about 13% of the
national rate. We use this prior.

The contrast is drawn non-centred, since the data inform it weakly: the
case composition sees it only through its product with the confirmation
contrast, and the province occupancy splits only through its product with
the patch incidence.

With one patch the national probability is the patch's and nothing is
sampled.

Returns `(; ascertainment, relative, log_odds, sd)`: the patch
probabilities, each over `centre`, the logit contrast and `τ`.
"""
@model function province_suspected_ascertainment_model(
        n_patches::Integer, centre::Real;
        sd_prior = truncated(Normal(0, 0.5); lower = 0),
        offset_prior = Normal(0, 1),
        basis = sum_to_zero_basis(max(n_patches, 1))
    )
    if n_patches <= 1
        return (;
            ascertainment = fill(centre, max(n_patches, 1)),
            relative = ones(typeof(float(centre)), max(n_patches, 1)),
            log_odds = zeros(typeof(float(centre)), max(n_patches, 1)),
            sd = zero(float(centre)),
        )
    end
    τ_susp ~ sd_prior
    z_susp ~ product_distribution(fill(offset_prior, n_patches - 1))
    log_odds = sum_to_zero(sum_to_zero_factor(basis, τ_susp), z_susp)
    ascertainment = _logit_shift(centre, log_odds)
    return (;
        ascertainment, relative = ascertainment ./ centre, log_odds,
        sd = τ_susp,
    )
end
