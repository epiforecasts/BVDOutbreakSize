module BVDOutbreakSize

using Statistics: quantile, mean, cor, median, cov, std, var
using LinearAlgebra: cholesky, Symmetric, I, Diagonal, diag,
    issuccess, LowerTriangular, dot, BLAS
using ComposableRecurrences: ComposableRecurrences, Recurrence, Convolution,
    PerStratum, TimeVarying, Primary, Depletion, Redistribute,
    Allocate, Flow, Share, Split, Truncate, Derived, Survival, Pressure,
    Trace, kernel_weights, delay_masses, window_sums, Normalised, Increments,
    exponential_history
## Loaded for ComposableRecurrences' dual-number extension, which takes the
## local derivatives of `Derived` parameters.
using ForwardDiff: ForwardDiff
using TOML: TOML
using Printf: Printf
using DataFrames: DataFrame, rename, select, Not, nrow
using Chain: @chain
using Random: AbstractRNG, MersenneTwister
using Dates: Date, Day, date2epochdays, epochdays2date, now
using ADTypes: AutoMooncake
using Mooncake: Mooncake
using Preferences: @load_preference
using Turing: @model, @addlogprob!, @varname, MCMCThreads, NUTS, Prior,
    sample, to_submodel, predict, returned
using Turing.DynamicPPL.Bijectors: VectorBijectors
using Turing.DynamicPPL: InitFromPrior, InitFromVector, LogDensityFunction,
    Model, VarInfo, contextualize, filldist, getlogjoint, init!!,
    is_extracting_colon_eq_values, logjoint, link
import AbstractMCMC
import FlexiChains
using DocStringExtensions: @template, DOCSTRING, EXPORTS, IMPORTS, TYPEDEF,
    TYPEDFIELDS, TYPEDSIGNATURES
import Distributions
using Distributions: Distribution, pdf, cdf, logpdf, Poisson,
    NegativeBinomial, BetaBinomial, Binomial, Normal,
    LogNormal, Beta, Chi,
    Gamma, TDist, truncated, censored, product_distribution,
    Dirichlet, Multinomial, DiscreteUniform
using ComposableTimeSeries: RandomWalk
## Loaded for ComposableRecurrences' extension, which censors a delay to
## daily masses.
using CensoredDistributions: CensoredDistributions
using StatsFuns: logit, logistic, logaddexp
using SpecialFunctions: beta_inc, logbeta, loggamma
import CairoMakie
import AlgebraOfGraphics as AoG
import PairPlots
import JSON
using CairoMakie: Figure, Axis, hist!, density!, vlines!, hlines!, vspan!,
    lines!, scatter!, band!, linesegments!, scatterlines!

export JOINT_FIT, BASELINE_FIT, FROZEN_FIT,
    REPORT_SCENARIOS, REPORT_SCENARIOS_CI,
    CHAMLA_CONFIRMED_CENTRAL, CHAMLA_CONFIRMED_W12,
    ITURI_POPULATION, ITURI_DAILY_TRAVEL,
    ITURI_DAILY_TRAVEL_SD, RENEWAL_START_LEAD, RT_WALK_LEAD,
    RT_INTERVENTION_RAMP, ONSET_REPORT_MAX_DELAY,
    load_observations, freeze_observations,
    load_onset_curve,
    OBSERVATION_STREAMS, STREAM_REPORTING_GRACE_DAYS,
    stream_id, stream_forecast_columns,
    history_first_date, history_last_date,
    stream_first_date, stream_last_date,
    stream_reporting,
    stream_report_status,
    summary_table, posterior_summary, median_interval_text,
    markdown_table, MarkdownTable, finite_round, join_names,
    patch_summary_table, patch_overview_table, joint_log_rt_draws,
    province_bed_table,
    patch_headline, province_summary_table, province_forecast_headline,
    province_cfr_table, province_forecast_table,
    province_forecast_vs_truth, plot_province_forecast,
    forecast_provinces, province_share_draws, PROVINCE_FORECAST_METHOD,
    plot_province_forecast_detail, plot_cases_rt,
    fit_diagnostics, diagnostics_table,
    parameter_diagnostics, worst_parameters_table,
    family_diagnostics_table, diagnostic_spread_table,
    sampler_by_chain_table, divergence_location_table,
    diagnostic_contrast, diagnostic_contrast_table,
    streams_table, comparison_table,
    bias_sample, stream_calibration, province_composition_panels,
    province_count_panels,
    onsets_over_time,
    crps_sample, log_crps_sample, crps_decomposition, score_draws,
    forecast_score_overview, forecast_score_by_horizon,
    forecast_score_by_release, forecast_score_by_vintage,
    drop_individual_fit_columns,
    drop_degenerate_fit_column, select_fit_role, scored_overlay,
    drop_superseded_forecasts, SUPERSEDED_FROZEN_FORECASTS,
    drop_rescanned_onset_windows,
    nuts_sample, fit_parallel, default_adtype, enzyme_adtype,
    ViablePrior, viable_prior_init,
    progress_callback, tensorboard_callback,
    combined_callback, fit_callback,
    plot_cumulative_cases, plot_cumulative_trajectories,
    plot_stream_trajectories,
    plot_density_overlay, plot_prior_predictive,
    plot_posterior_predictive, plot_posterior_predictive_grid,
    plot_pair, plot_start_date_pair, plot_estimate_comparison,
    plot_correlation_heatmap, plot_stream_pairs, plot_recovery,
    plot_estimate_evolution, plot_evolution_by_group, area_evolution_groups,
    plot_forecast_overlay, plot_forecast_relative_skill,
    plot_forecast_skill_by_vintage, plot_forecast_skill_by_cutoff,
    plot_forecast_crps_by_horizon,
    plot_projection_comparison,
    plot_scenario_comparison,
    plot_cfr_prior, plot_vintage_conditional_ppc,
    plot_vintage_incidence_ppc, plot_stream_calibration,
    plot_rt, plot_rt_streams, plot_rt_patches,
    plot_infections_patches, plot_imports_patches,
    plot_patch_summary,
    plot_province_composition_ppc, plot_province_split_ppc,
    plot_rt_zones,
    plot_zone_shares, plot_zone_forecast, plot_zone_ranking,
    plot_zone_comparison, zone_summary_table,
    plot_rhat_spread, plot_parameter_index_diagnostics,
    plot_divergence_locations, plot_diagnostic_contrast,
    reconstruct_rt, reconstruct_patch_rt, fitted_onset_hazard,
    onset_nowcast_draws, plot_onset_nowcast_grid,
    predict_no_onward_deaths, plot_no_onward_deaths,
    forecast_draws, forecast_reported, forecast_stream, forecast_table,
    forecast_archive,
    province_forecast_archive,
    forecast_onsets, onset_forecast_table,
    plot_forecast,
    plot_forecast_latent, plot_forecast_beds, plot_forecast_flows,
    forecast_vs_truth,
    plot_forecast_vs_truth, plot_forecast_vs_truth_latent,
    plot_forecast_beds_vs_truth,
    delay_corrected_cfr, delay_corrected_confirmed_cfr,
    infection_state_weights, point_prevalence, patch_prevalence,
    zone_prevalence, prevalence_overview, prevalence_table,
    plot_prevalence_ranking,
    confirmed_cfr_table, plot_confirmed_cfr,
    # renewal helpers
    renewal_infections, convolve_delay, convolve_pmf,
    discretise_censored,
    euler_lotka_r, r_to_R0, doubling_time, seed_infections,
    confirmed_break_correction,
    seed_at_renewal_start,
    knot_days, future_knot_days, ForecastHorizon, horizon_days,
    with_horizon, forecast_days, generator_joint, recovery_observed_varnames,
    simulate_recovery, recovery_logweight, recovery_data,
    recovery_density_check, recovery_fit,
    recovery_table, recovery_verdict, recovery_seed_verdicts,
    recovery_overall, recovery_summary, recovery_chain_diagnostics,
    forecast_recovery_table,
    interpolate_knots, deviation_knots, deviation_knot_dims,
    relative_multiplier,
    sigmoid_ramp, seeding_age, lognormal_meansd,
    safe_rate,
    # prior / latent submodels
    censored_delay_model, gamma_delay_model, onset_to_death_model,
    nejm_onset_to_sample,
    generation_interval_model, rt_walk_model,
    exponential_growth_model, infection_model,
    onset_incidence_model,
    genetic_seeding_model,
    cfr_model, traveller_volume_model, test_positivity_model,
    isolation_admission_model, isolation_severity_model,
    bed_capacity_walk_model, recovery_probability_model,
    death_ascertainment_model, background_cfr_model,
    background_pooling_model,
    background_walk_model,
    expand_vintage_rate,
    test_sensitivity_model, test_specificity_model, lab_delay_model,
    confirmed_overdispersion_model,
    severity_enrichment_model,
    death_testing_fraction_model, death_testing_scaling_model,
    specimen_intensity_model,
    surveillance_dispersion_model, pooled_dispersion_model,
    independent_ascertainment_model, pooled_ascertainment_model,
    # observation models
    deaths_model, reported_cases_model, confirmed_cases_model,
    confirmed_positivity_windows, confirmed_break_offset,
    break_step_centres,
    confirmed_deaths_model,
    treatment_flow_model, recovered_model,
    exports_model, exports_deaths_model,
    safe_studentt, onset_report_cdf, onset_report_cdf_extrapolated,
    onset_report_cdf_table,
    onset_report_G, onset_report_F, onset_nowcast,
    onset_report_anchor, onset_report_anchor_series,
    onset_report_moments, onset_report_scales, onset_report_scale,
    onset_report_expected_total,
    onset_report_ascertainment, onset_detection_step, onset_detection_day,
    onset_report_hazard_model,
    onset_ascertainment_model, onset_reporting_model,
    # joint composers
    exports_only_model, deaths_only_model, cases_only_model,
    confirmed_only_model, confirmed_deaths_only_model,
    treatment_only_model,
    exports_deaths_only_model, exports_joint_only_model, bvd_joint,
    onsets_only_model,
    PROVINCE_NAMES, PROVINCE_LABELS, PROVINCE_POPULATIONS,
    PROVINCE_CENTRES, PROVINCE_MEMBERS,
    PROVINCE_SOURCE_NAMES, PROVINCE_SOURCE_POPULATIONS,
    PROVINCE_SOURCE_CENTRES,
    PROVINCE_DISTANCE_DECAY, haversine_km,
    province_distance_matrix, province_importation_kernel,
    province_increment_matrix, province_recent_counts,
    zone_increment_matrix, zone_reattribution_days,
    zone_cumulative_falls, load_health_zones,
    joint_fit_args, patch_fit_args, production_joint,
    default_breakpoint,
    province_lab_increment_matrix, background_split_model,
    province_care_observations, incomplete_capacity_days,
    patch_capacity_share_model, background_admission_share_model,
    patch_infections,
    implied_national_Rt, implied_national_Rt_at,
    patch_rt_model, patch_infection_model,
    province_export_pressure_model, province_suspected_ascertainment_model,
    province_composition_model, composition_shares, composition_split_model,
    # health-zone model
    bvd_zone, fit_zone, zone_fit_inputs, zone_parent_inputs,
    zone_share_renewal, zone_meld_block, zone_forecast_block,
    zone_week_midpoints,
    zone_correlation_factors,
    zone_parent_scale, zone_parent_epsilon, zone_draw_mixing,
    zone_deformation, zone_meld_check,
    reconstruct_zone_shares, reconstruct_zone_rt, zone_infections,
    zone_patch_infections, zone_patch_level_check,
    zone_forecast, zone_forecast_draws, zone_forecast_archive,
    ZONE_FORECAST_METHOD,
    zone_overview_table, zone_headline, zone_forecast_probabilities,
    zone_recent_cases,
    zone_last_case_dates, zone_parent_extract, zone_subset,
    zone_forecast_table, zone_forecast_truth, zone_forecast_vs_truth,
    zone_forecast_scores, zone_composition_ppc, zone_composition_draws,
    zone_score_key, zone_score_rows,
    zone_composition_calibration, plot_zone_composition_ppc,
    zone_diagnostics_table, zone_sampler_diagnostics

## Distributions a submodel writes on the right of `~`. Public, not
## exported. `public` is Julia 1.11 syntax, so it is parsed only there and
## Julia 1.10 still loads the package.
@static if VERSION >= v"1.11.0-DEV.469"
    eval(
        Meta.parse(
            "public NegBinomialVector, CensoredNegBinomialVector, " *
                "StudentTVector, BetaBinomialVector, SplitCountVector, " *
                "SafePoisson, SafeNegBinomial"
        )
    )
end

include("docstrings.jl")
include("constants.jl")
include("data.jl")
include("onset_curve.jl")
include("sampling.jl")
include("renewal.jl")
include("sum_to_zero.jl")
include("summaries.jl")
include("diagnostics.jl")
include("scoring.jl")
include("counterfactual.jl")
include("forecast.jl")
include("confirmed_cfr.jl")
include("plots.jl")
include("maps.jl")
include("models/priors.jl")
include("models/observation_distributions.jl")
include("models/observations.jl")
include("models/joint.jl")
include("models/fit_args.jl")
include("recovery.jl")
include("models/zone.jl")
include("zone.jl")
include("prevalence.jl")

## Off leaves Mooncake to derive the kernels itself, which is what an A/B
## of the speedup compares against:
##   set_preferences!(BVDOutbreakSize, "mooncake_rules" => false)
## Included after the models, since some rules are on observation helpers.
if @load_preference("mooncake_rules", true)
    include("mooncake_rules.jl")
end
include("precompile.jl")

end # module
