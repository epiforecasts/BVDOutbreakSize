# News

Release notes for BVDOutbreakSize.
Major versions of the report are kept as [GitHub Releases](https://github.com/epiforecasts/BVDOutbreakSize/releases); each push to `main` also republishes the rendered analysis and the `output/` artifacts.

## Unreleased

### Report

- Each results release has `rt_draws.csv`, the joint draws of the log reproduction number at the cut-off for the nation and each province (#1235).

### Model

- The negative binomial count streams score each count from its dispersion and mean rather than from a success probability.
  An expected count on its floor with cases observed now has the right density and gradient (#1298, #1299).
  Other values are unchanged to rounding.
- A Gamma delay narrow enough for its gamma function to overflow, with a shape above about 125, keeps its own daily weights rather than taking the uniform fallback (#1297).
  Other delays are unchanged to rounding.
- The in-care confirmation modifier now scales the cumulative confirmation hazard, `1 - (1 - h)^ρ`, rather than the daily chance `ρ h`.
  The daily chance can no longer pass one, as it did in 7 of the 2,000 published draws.
  Every draw changes slightly.
- An expected count that is negative or not finite now gives a `NaN` density, so the sampler rejects the proposal.
  So does a dispersion, a share, a scale or a delay that is not finite, or a delay with no mass inside its window.
  Before, each was replaced by a stand-in value, which could hide a fault.
  Values near the fit are unchanged.
- A health-zone draw in which no zone of a province has any force of infection, but the province has infections, gives `NaN` rather than no infections.
- Test positivity, the reporting level of the onset curve and the recovery probability are written so that they stay between zero and one, and their limits are removed.
  Values are unchanged to rounding.

### Infrastructure

- A health-zone fit is reused only with the national fit it was made from (#1311).
  Its cache key now holds a digest of that fit, and its artifact no longer carries a copy of it.
- The recovery check draws its simulated outbreaks from the prior the model is fitted with, including the term that ties the onset-to-sample delay to its published mean and median.
  Each seed now gives a different outbreak, so earlier recovery results do not carry over (#1315).
- Enzyme differentiates the joint and the health-zone model on Julia 1.13 and matches Mooncake.
  Mooncake stays the default, as Enzyme takes about half an hour to compile the joint and is slower per gradient.
- CensoredDistributions, ComposableRecurrences and ComposableTimeSeries are pinned to development commits ahead of their releases.
  ConvolvedDistributions and EpiAwareADTools are listed only to be pinned, as Julia 1.12 needs both to resolve, and go once they are released.
  The delay discretisation takes its daily masses from ComposableRecurrences.
  The zone model reads its imports from the recurrence, and `zone_mixed_outputs` is removed.
- The random walk on log Rt is ComposableTimeSeries' `RandomWalk`, and `RandomWalkVector` is removed.
- The lower compat bounds of Distributions and SpecialFunctions rise to 0.25.130 and 2.5, which EpiAwareADTools needs.
- Functions that nothing but the tests used are removed.
  `stream_first_date` is `history_first_date` on the stream's history.
  `plot_prior_predictive` is `plot_posterior_predictive` with `predictive_label = "Prior"`, and `plot_posterior_predictive_grid` is that function once for each fit.
  `comparison_table` compared an outbreak size with the intervals `posterior_summary` gives.
  `province_share_draws` divided the draws of `forecast_provinces` by their total.
  `independent_ascertainment_model` has no replacement, and the model uses `pooled_ascertainment_model`.
- Turing is limited to 0.46 for the refit that follows this change, so that the sampler stays the same.
  The limit is temporary.
- The ComposableRecurrences pin moves to `6e333f33`, its `main` ahead of the 0.2.0 release (#1295).
- The minimum Julia version is now 1.12, as ComposableRecurrences now requires it.
  The oldest-Julia test cell and the downgrade job run on 1.12.
- The lower compat bounds of ADTypes, CairoMakie, DataFrames, Distributions, FlexiChains, ForwardDiff and LogDensityProblems rise to those the test environment already requires.
  On Julia 1.12 Pkg applies the workspace's compat bounds together, so the downgrade job could not resolve the lower ones.
- Two tests look up a draw's variables by `@varname` rather than by symbol, as DynamicPPL 0.41 and 0.42, which the Turing floor admits, take only the former.

### Data

- The model cut-off advances from SitRep 200 (30 November) to SitRep 228 (28 December) (#1294, #1296, #1302, #1308, #1309, #1312).
  SitReps 201 to 228 print no symptom-onset figure.
  SitRep 228 adds Kamango (Nord-Kivu) as a new health zone, and its cumulative deaths rise 45 against the 43 it prints while Ituri's zones are harmonised.
  SitRep 226 harmonises the Kayna and Alimbongo zones, adding 34 cases and 14 deaths beyond its printed daily counts.
  Its isolation tile excludes Nord-Kivu, so that day is left out of the national isolation series.
  SitRep 213 adds a Nord-Ubangi case and death that its printed daily counts do not carry, and the cumulative totals include them.
  SitRep 212's laboratory bullets carry the editors' working notes, so only its unambiguous counts enter.
  The isolation tile of SitRep 203 is left out, since it sits below its province paragraphs.
  The Sud-Ubangi care paragraphs of SitReps 219 and 220 describe 8 to 10 December, so they are left out of the province isolation block.
  Fitted values change with the new data.

## v4.0.0

Changes since v3.3.0.

A major version: the recurrences and convolutions run on ComposableRecurrences.jl, and the data run to SitRep 200.

### Infrastructure

- Every recurrence, convolution, computed delay kernel and binned running total runs on [ComposableRecurrences.jl](https://github.com/EpiAware/ComposableRecurrences.jl), pinned by commit in `Project.toml` (#1152).
  The hand-written kernels and their Mooncake rules are removed.
  Values and gradients match v3.3.0 to round-off, so fitted values change only by sampling noise.
  A zero-weight lag now gives `NaN` for an `Inf` input, as IEEE arithmetic does.
- The ComposableRecurrences pin moves to `cc74265e`, and more of the package replaces code kept here (#1289).
  The growth rate and its inverse, the seeding curve, the zone model's sums from before its grid and the reported onset total call the package.
  `euler_lotka_sums`, `_onset_columns!` and the hand-written Mooncake rule for the growth rate are removed.
  The calls that record a trace use the package's typed markers and read each modifier's trace by name.
- The implied national reproduction-number trajectory takes its denominator from one ComposableRecurrences `Convolution` on lags 1 onwards, so the national Rt plots and the forecast Rt share one implementation (#1285).
  The cut-off `R_T` keeps its single-day sum, and the values are unchanged.

### Data

- The model cut-off advances from SitRep 194 (24 November) to SitRep 200 (30 November) (#1281, #1290).
  SitReps 195 to 200 print no symptom-onset figure (#1262).
  The isolation tile of SitRep 199 is left out, as on SitReps 179 and 180, since it sits below its province paragraphs.
  SitRep 200's Haut-Uélé care paragraph repeats SitRep 199's and is left out of the province care blocks.
  Fitted values change with the new data.

### Fixed

- The national reproduction-number plots and trajectories show the effective reproduction number, read off the infections summed over the provinces as the latest reproduction number is (#1283).
  They had drawn the national walk times the national susceptible fraction, the unweighted centre of the provinces' reproduction numbers, which sat below the reported value.
  The province page's grey national band and the national rows of `province_timeseries.csv` change with it.

## v3.3.0

Changes since v3.2.0.

A minor version: each province's walk in its share of the background admissions starts at its own first printed admission, and the data run to SitRep 194.

### Model

- Each province's walk in its share of the background admissions starts at its own first printed admission rather than at the first printed admission of any province (#1273, #1275).
  Nord-Ubangi first prints admissions on 12 November, so its level had been set on a day with no Nord-Ubangi data. That level, months of walk steps and the walk scale traded off along a ridge, and the joint fit failed its convergence gate on the province care shares.
  Fitted province care shares change.

### Data

- The model cut-off advances from SitRep 188 (18 November) to SitRep 194 (24 November) (#1274, #1278).
  SitReps 189 to 194 print no symptom-onset figure (#1262).
  The isolation tiles of SitReps 189 to 192 are left out, as on SitReps 181, 182, 184 and 186 to 188 (#1266).
  The tiles of SitReps 193 and 194 are kept, since they are close to their province paragraphs.
  The SitRep 190 and 192 Haut-Uélé care paragraphs repeat the day before's census, so they are left out.
  SitRep 192's Ituri census (68, against 347 the day after) is left out as a misprint.
  Kibirizi (Nord-Kivu) enters the health-zone blocks on SitRep 192.
  Fitted values change with the new data.

## v3.2.0

Changes since v3.1.0.

A minor version: the health-zone stage draws its province infections apart from the delays, and the data run to SitRep 188.

### Model

- The health-zone stage draws the weekly province infections independently of the importation intensities and the delays, so its province totals no longer fall below the joint model's (#1122).
  The zone in-sample page compares the two by province, and fitted zone values change.

### Data

- The model cut-off advances from SitRep 171 (1 November) to SitRep 188 (18 November) (#1251, #1254, #1257, #1261, #1265, #1270, #1272).
  SitRep 172 (2 November) is not on insp.cd, so 173 follows 171.
  SitRep 177 was published with its editors' review notes in the text, and the Ituri care census and Nord-Kivu admissions they flag as wrong are left out.
  Watsa (Haut-Uélé) joins the health-zone blocks at SitRep 181.
  SitReps 179 to 188 print no symptom-onset figure (#1262).
  The isolation tile on SitReps 181, 182, 184 and 186 to 188 and the Nord-Kivu beds from SitRep 183 are raised in #1266.
  SitRep 186 withdraws two Tshopo deaths that SitRep 185 marked as under harmonisation, so the health-zone and province death blocks skip 15 November (#1269).
  Fitted values change with the new data.
- Tests pin the SitRep 181 and 183 province care exclusions (#1267).

## v3.1.0

Changes since v3.0.0.

A minor version: every affected province is its own patch, the importation kernel is centred on gravity mobility, and the province case-fatality ratios and detection probabilities lie between zero and one by construction.

### Performance

- The health-zone kernel blocks and import fractions are each built in one Mooncake rule.
  The model does not change.
- Fits run BLAS on one thread while the chains sample, each chain calling it on its own thread.
- The per-patch Rt matrix and importation fractions are each built in one Mooncake rule.
  The model does not change.
- The per-patch onsets and the onsets carried to confirmation go through the per-patch row convolution rule.
  The model does not change.
- The per-patch treatment kernels (the patch rows through a delay, the demand share-out and the capacity and background admission shares) have hand-written Mooncake rules (#1217).
  The model does not change.
- The censored delay PMFs (Gamma, LogNormal and Weibull) have a closed-form Mooncake rule.
  The model does not change.
- The treatment flow no longer re-splits each patch's BVD admissions by weights of one when the per-patch reports carry the suspected-case detection (#1212).
  The model does not change.
- The sum-to-zero bases the patch submodels build on every evaluation pass no derivative, so Mooncake no longer tapes them (#1213).
  The model does not change.
- The province compositions skip stick-breaking rows with no trials and no count, which score exactly zero, so the composition gradient is about 27% faster with bit-identical results (#1195).
- A hand-written Mooncake rule bins the per-patch confirmed and death rows to the province vintages in one call, about 8x faster on that step with bit-identical results (#1200).
- Hand-written Mooncake rules for the health-zone pre-grid convolution and vintage window weights keep the per-draw rebuild of the zone delays to about 5% of the full zone gradient, from 24% without them (local timings in #1085).
- The health-zone relative ascertainment and fatality multipliers take their sum-to-zero basis from the model inputs, built once per fit rather than on every gradient (#1081, resolves #1048).
  This cuts the zone gradient by about 5%, with the timings in #1081.
  The model does not change.

### Model

- The onset-to-admission Gamma scale prior is `LogNormal(log(3.694), 0.32)` at the onset-to-report, onset-to-detection and onset-to-death delays, and fitted values change (#1087).
- Every affected province is its own patch, so the joint model has eight patches rather than Ituri, Nord-Kivu, Haut-Uele and a pooled `other` (#1147).
  SitRep 155 (16 October) reports the first confirmed cases in an eighth province, Nord-Ubangi, and the maintainers chose to give it its own patch.
  Giving Nord-Ubangi, with 2 cases, its own patch while Tshopo, with 59 by 10 October, stayed pooled would have broken the rule the pooling rested on, so Sud-Kivu, Tshopo, Bas-Uele and Sud-Ubangi become patches too.
  The new patches take the existing per-patch priors, so no prior is added or changed.
  Their reproduction-number deviations, ascertainment and lethality are informed mostly by the priors those parameters share across patches.
  The gravity kernel now sends each small province's exports to its own neighbours: about half of Nord-Kivu's go to Sud-Kivu, and about a third of Nord-Ubangi's go to Sud-Ubangi.
  The parameter count grows with the patch count, so fitted values change and the fits need rerunning.
  Archived release forecasts for the `other` patch are still scored against its four provinces.
  The patch figures take their default colours from the eight-colour zone palette, so no two patches share a colour.
  The zone composition calibration leaves out a patch with no zone counts to score for a stream, rather than giving it an empty row that broke the calibration plot.
- The importation kernel's log flows have a multivariate normal prior whose mean is the log gravity kernel, so gravity is the prior and each flow's log deviation is the data's departure from it (#1030).
  The covariance is a destination effect correlated with each province's origin deviation plus a double-centred flow term whose correlation matrix ties each flow to its reverse, and each origin's export total is held.
  The deviation is drawn non-centred on a rectangular square root of the covariance, which leaves out the shift shared within an origin's column and so has no Cholesky factor.
  Fitted values change.
- The health-zone importation kernel samples its distance decay and a log weight per destination zone, holding each origin's total into every province (#1030).
  The decay's `LogNormal(0, 1)` prior has its median at the fixed inverse-distance decay it replaces.
  Fitted values change.
- The four daily treatment-centre flows (admissions, in-care deaths, rule-outs and absconds) take a negative-binomial dispersion of their own, rather than the dispersion of the occupancy, beds and in-care census (#1103).
  At 100 draws of the joint posterior from the docs CI run 37423718825, the shared dispersion sat at 546 (322 to 1472), set by the stocks, and the flows scattered 2.1 to 5.0 times the variance it allowed (Pearson dispersion index by stream).
  A dispersion fitted to the flows alone at those draws is about 14 and raises their log-likelihood by about 94.
  As a seventh pooled stream it shared the wide pooling spread the stocks need, and the joint fit did not converge (R-hat 1.14, bulk ESS 21, worst in the province capacity shares).
  The flow dispersion is centred on the stock dispersion, with log(1/√k_flow) Normal about log(1/√k_iso) with SD log(3)/2 and drawn directly.
  The offset is the log ratio of the flows' extra coefficient of variation to the stocks'.
  Its prior is set a priori, not from a fit: zero nests the shared dispersion, a threefold ratio either way sits at two SDs.
  Those fits show the problem and were not used to set the prior.
  Fitted values change.
  The flows carry less weight, so the in-care fatality, stays and admission rates they inform can widen.
- The background split and the bed capacity shares draw their sum-to-zero deviations in centred form, on the scales $\tau_{\text{bg}}$ and $\tau_{\text{cap}}$, so `z_bg` becomes `y_bg` and `z_cap` becomes `y_cap` (#1123).
  The data pin each deviation rather than its scale, so the non-centred form tied the standard-normal draws to the scale along a funnel.
  On the joint posterior of the #1101 fit, whose model is the one before this change, the log scale correlates with the log mean square of its standard-normal draws at −0.93 for the background split and −0.96 for the capacity shares.
  Both scales are among the slowest-mixing parameters of recent CI fits.
  The two submodels lose their `offset_prior` keyword, which the centred form has no use for.
  This is an exact reparameterisation with the same prior and likelihood, so fitted values change only by sampling noise.
- The national reproduction-number walk samples each knot after the first as the total log $R_t$ on its knot day, intervention ramp included, and centres the walk on those knots net of the ramp, so `rt_state.z` becomes `rt_state.log_Rt_knots` (#1124).
  It is a reparameterisation and the model is unchanged: the prior, the effect bound and every density are the same, and the log density agrees at mapped points.
  In the old coordinates the intervention effect, the growth rate and the early knots traded off along one stiff direction, the national $R_t$ level, which set the joint's step size.
  On draws from the main-model posterior the largest eigenvalue of the diagonally scaled Hessian falls from 2.6–5.3e5 to 0.4–1.4e5, and fixed-step NUTS probes stay stable at a step of 0.0045 against 0.002 (figures in the pull request).
  Fitted values change only by sampling noise.
- The bed capacity walk samples the first week's growth directly, from the exact prior of the base growth plus the first step, so the first step is no longer a separate draw (#1102).
  The capacity only first moves over the first week, so the data saw the base growth and the first step only through their sum, and that pair formed one of the capacity ridges reported in #1084.
  With every other parameter of the treatment-only fit held at a posterior draw, the capacity block needs 1.8 to 2.6 times fewer gradients per effective draw of its slowest parameter, the step scale $\sigma_{\text{growth}}$, and has no divergences against 7 and 1 (two draws, figures in the pull request).
  The model is the same with one dimension fewer, so fitted values change only by sampling noise.
- The province deviation level at the first knot is drawn centred on its scale `σ_level` rather than as `σ_level` times a standard normal (#1083).
  The province data pin the level, so the scale and the standard-normal draw traded off along a curved ridge.
  With every other parameter held at a posterior draw, the centred level samples `σ_level` with 18 to 34 times fewer gradients per effective draw (two draws, figures in the pull request).
  The model is the same, so fitted values change only by sampling noise.
- The onset triangle's read SD prior is `LogNormal(log 0.3, 0.5)`, centred on one figure pixel, in place of `LogNormal(log 1, 0.5)` (#1099).
  Rounding of each read has its own variance term, so the read SD is the error beyond it, and one count spans a median of 3.2 pixels across the digitised figures (`data/onset_curve_figures.csv`).
  The three published fits results-2720, results-2817 and results-2847 put the read SD between 0.16 and 0.29 counts (90% intervals), below the old prior's 1st percentile and inside the new prior's 90% range of 0.13 to 0.68.
  Fitted values change.
- The health-zone model samples the joint's generation-interval and delay parameters with its weekly patch infections from the melded normal, and each draw rebuilds its generation interval and delays from them (#1085).
  They were fixed at their joint posterior means, so the zone results carried none of their uncertainty.
  Fitted zone values change slightly: the zone reproduction-number intervals widen a little, and the zone death composition can shorten the onset-to-death delay the zones read.
- The health-zone case delay includes the onset-to-report step, so it is the delay the joint's province compositions apply to infections (#1085).
  It ran from infection to receipt without that step, about two and a half days short at the posterior mean.
- The onset reporting hazard draws its delay deviations in centred form, on the scale $\sigma_{h0}$, so `z_h0` becomes `y_h0` (#1060).
  The triangle pins the hazard between two and eleven days' delay, and the non-centred form tied those deviations to $\sigma_{h0}$, which failed the joint fit's convergence check (R-hat 1.10 and 28 bulk effective samples, reported in #1060).
  On local onsets-only fits at two seeds (two chains of 500 draws each, reported in the pull request) the centred form raises the bulk effective samples of $\sigma_{h0}$ from 106 and 54 to 476 and 396, with the same posterior.
  The prior is unchanged, so fitted values change only by sampling noise.
- The capacity growth SD prior is `N⁺(0, 0.05)`, so its 95th percentile covers the fitted 0.07; fitted values change (#1050).
- The cut-off and forecast beds, occupancy and admissions are built by province and summed to the national figures, with nothing capped: each province's beds are its share of the capacity walk, and its forecast runs the fitted stock forward (#958).
  The forecast draws the national occupancy and admissions from the national negative binomial and splits each across the provinces by the fitted split and its overdispersion, so the national forecast keeps the fitted spread.
  The national bed shortfall is the bed demand above the national beds; each province's patients above its own beds are reported by province.
- The provinces' 24h admissions are fitted as a split of the national admissions (#958).
  Each province's share of the non-BVD admissions is its share of the non-BVD suspects moved by a sum-to-zero level (scale `Normal⁺(0, 0.5)`) and a weekly random walk over the printed days, which nest the constant share at zero.
  A province that never prints admissions keeps its share of the non-BVD suspects.
- Each province's case-fatality ratio is the national ratio shifted by a sum-to-zero contrast on the logit scale, so it lies between zero and one by construction (#1149).
  It was the national ratio times a log-scale multiplier, which nothing bounded, and one draw of 2000 in the SitRep 154 fit put Nord-Kivu at 1.06.
  The province point prevalence rejected that draw and failed the province page.
  The death composition's severity multiplier is now the province ratio over the national one, and a zero contrast still gives every province the national ratio.
  The contrast's half-normal scale is 0.15 on the logit scale, which at the prior mean ratio of 0.33 is about the previous 0.1 on the log scale.
  The health-zone fatality is built the same way, as a logit shift of its province's ratio at the joint posterior mean, with the same change of scale prior.
  The zone point prevalence shifts each joint draw's province ratio by the zone's contrast, so it no longer caps the zone ratio at one.
  Fitted values change and the joint and zone fits need refitting.
- Each province detects a BVD onset as a suspected case with its own probability, the DRC ascertainment shifted by a sum-to-zero contrast on the logit scale, so it lies between zero and one by construction (#1153).
  The national BVD suspected cases are each province's onsets through the onset-to-report delay times its probability, summed, and the suspected-case, laboratory, isolation and onset-curve streams read that sum.
  The DRC ascertainment is now the logit centre of the province probabilities, so the report gives the national suspected-case ascertainment as those probabilities weighted by the province onsets to the cut-off, recorded as `p_drc_national` and published alongside `p_drc`.
  The case composition's sum-to-zero log contrast becomes the confirmation contrast, which carries the provincial differences in testing, and the relative case ascertainment is the detection times that contrast.
  The detection spread takes a half-normal scale of 0.5 on the logit scale, about 0.125 on the log scale at the prior centre of 0.75, and the confirmation contrast keeps its scale of 0.3 on the log scale.
  The province occupancy splits carry the detection but no longer the confirmation contrast, since a suspect is admitted before testing.
  A zero detection spread gives the previous model, except that the occupancy splits then use incidence alone.
  The province point prevalence reads each province's detection directly, so it no longer rescales the relative ascertainment or caps it at one.
  The zone point prevalence shifts that probability on the logit scale by the log of the zone's relative ascertainment.
  The zone stage centres its ascertainment spread on the province spread of detection times confirmation, recorded as `province_ascertainment_log_sd`, rather than on the confirmation spread alone.
  Fitted values change and the joint fit, and everything fitted from it, needs refitting.

### Data

- A `[skip_dates]` manifest block leaves listed vintages out of a loaded history while keeping them in the manifest as printed, so a report whose cumulative a later report withdraws merges into the next window rather than reading as a fall (#1194).
- The model cut-off advances to SitRep 171, 1 November.
  Confirmed cases rise 65 and confirmed deaths 23, both equal to the printed counts.
  The isolation tile (961) is the sum of the provinces without Haut-Uélé, which sent no care data, and is kept.
  `data/onset_dashboard_history.csv` adds the dashboard snapshot of 3 November.
  Fitted values change with the new data.
- The model cut-off advances to SitRep 170, 31 October.
  SitRep 170 drops the SitRep 169 Ituri harmonisation without comment, so its national confirmed deaths (5 103) fall 269 below SitRep 169's 5 372.
  30 October is skipped for the national, province and zone deaths and the zone cases, so their 29 to 31 October step matches the two days' printed counts (#1188).
  `data/onset_dashboard_history.csv` adds the dashboard snapshot of 2 November.
  Fitted values change with the new data.
- The model cut-off advances to SitRep 169, 30 October.
  SitRep 169 harmonises Ituri's deaths, so national confirmed deaths step 346 against 32 printed.
  The step is recorded as printed, and whether 30 October becomes a break day is raised in #1188.
  Yakoma (Nord-Ubangi) joins the health-zone blocks at SitRep 167, and the laboratory scanner reads three new phrasings.
  The national bed capacity has no entry from 26 October, because Ituri prints no beds and the remaining provinces' sum falls below the isolation tile (#1190).
  `data/onset_dashboard_history.csv` adds the dashboard snapshots of 28 October to 1 November.
  Fitted values change with the new data.
- The model cut-off advances to SitRep 164, 25 October (#1185).
  Its isolation tile is blank, so the national isolation and bed series stop at 24 October, and Nord-Kivu's misprinted admissions are left out.
- The model cut-off advances to SitRep 163, 24 October (#1166).
  Haut-Uélé's care paragraph that day repeats SitRep 162's and is left out of the province care blocks, so the national bed capacity takes Nord-Kivu's 410 alone.
  `data/onset_dashboard_history.csv` adds the dashboard snapshot of 26 October.
  Fitted values change with the new data.
- 23 October is an occupancy reclassification break, because Ituri's start-of-day stock implied by its care paragraph falls 96 below the previous report's count while the same balance matched on the seven previous days (#1172).
  Fitted values change.
- Bas-Uélé's care paragraphs on SitReps 155 and 156 (16 and 17 October) repeat SitRep 154's word for word, so they are left out of the province occupancy block as stale carry-forwards (#1180).
  Fitted values change.
- The onset curve gains SitReps 151, 153 and 158, so its latest vintage is 19 October rather than 10 October (#1138, #1148).
  The reader now reads a short bar whose dark dead segment passes as outline, drops a column that carries the next bar's outline height, reads no bar from the band's pink beside the last outline, and lets two agreeing soft columns outvote a middle column under the dashed line.
  The rebuild adds 8 May to SitReps 133 and 134 and 2 May to SitRep 146, removes a 4 May bar from SitReps 112 and 143 to 145, and moves SitRep 120's 7 September from 17 to 24.
  SitReps 150 and 154 stay out, and #1154 gives the reasons.
- The model cut-off advances to SitRep 162, 23 October, and the onset curve gains SitRep 160, so its latest vintage is 21 October (#1154).
  SitRep 160 removes 10 cases and 1 death from Beni's cumulative with no note (#1159), so Nord-Kivu and the national total rise by less than the printed 24h counts.
  The reader now reads a bar from its outlined columns when every other column of its window has lost its top outline, and reads nothing left of the y-axis line, which also drops a 24 and 28 April bar of 1 from SitReps 106 and 107.
  SitReps 161 and 162 redraw SitRep 160's extract, so the onset curve does not add them.
  The care scanner reads Nord-Kivu's `patients sont pris en charge` with its CTE/CT fraction.
  `data/onset_dashboard_history.csv` adds the dashboard snapshots of 22 and 24 October.
  Fitted values change with the new data.
- Nord-Ubangi is the eighth source province (#1147).
  Its 2019 population, 1 425 000, is from the same INS *Annuaire statistique RDC 2020* table as the other seven.
  Its centre, (3.8889, 20.9641), is the WorldPop-weighted mean of its 11 health-zone centroids, printed by `task province-centres` from the same INRB-UMIE build as the other seven.
  The province, laboratory and zone blocks carry zero `nord_ubangi` series to SitRep 154, since no report before SitRep 155 names the province, and the zone blocks carry Wapinda at zero.
  `data/health_zones.csv` gains Wapinda and the zone map gains Nord-Ubangi's 11 zones, 178 in all.
  The scanners and `scripts/build_health_zones.py` recognise the province.
- The model cut-off advances to SitRep 159, 20 October (#1128, #1137, #1141).
  SitRep 142 (3 October) is not published on insp.cd, so every stream steps from 2 to 4 October.
  SitRep 145 prints no care section, so 6 October has a national isolation count and no province split.
  SitReps 147 and 149 print no Ituri alerts, so their suspect totals are partial and the suspected stream leaves out 8 and 10 October.
  The care scanner reads the care section where SitRep 146 renumbers it under PCI/EDS, and the laboratory scanner reads two misspellings of `échantillons` and a bullet with no sample noun.
  The onset curve adds SitReps 146 and 149; SitRep 147 stays out, and 148 with it as a reprint, because the reader takes the edge of a taller neighbour for its faded 6 October bar.
  SitRep 150 prints a Tableau 1 total of 9 065 against 9 066 in its own Tableau 2 and prose, so the confirmed and province series take the Tableau 2 figures, and its header misprints the report date as 12 October.
  The care scanner reads a patient count printed before its split or with no verb, and the laboratory scanner reads a count run into its noun.
  The onset curve does not add SitReps 150 and 151: the reader misreads a tick-column bar and a dead segment in 150 and takes the edge of 151's last bar for a 12 October bar the figure does not draw.
  SitRep 152 reprints SitRep 151's onset figure, so it stays out with it.
  The onset curve does not add SitReps 153 and 154 either, because on their larger renders the reader misplaces the bars around 14 May and drops 5 June from 154.
  The laboratory scanner reads positives worded as new confirmed cases against a sample count, and the care scanner reads a wrapped line that opens on a bracket, which also fills Sud-Kivu's 17 patients and 25 beds on 12 September.
  SitRep 155 (16 October) reports Nord-Ubangi's first 2 cases and 1 death, in Wapinda, and SitRep 158 its third case.
  SitRep 155's isolation tile repeats SitRep 154's while Nord-Kivu prints no count, so the isolation stream leaves out 16 October.
  From SitRep 156 Nord-Kivu prints its beds only as the fraction behind its CTE/CT occupancy rate, which gives 410 beds, and the care scanner reads that form.
  SitRep 159's Haut-Uélé care paragraph carries the day before forward, so the province care blocks leave it out, as for SitRep 152.
  The onset curve adds none of SitReps 155 to 159: 155 and 157 reprint earlier figures, 156 redraws SitRep 154's extract, and 158 and 159 misread 14 May as SitReps 153 and 154 do.
  `data/onset_dashboard_history.csv` adds the dashboard snapshots of 7, 8, 9, 12, 15, 16 and 19 October.
  Fitted values change with the new data.
  SitRep 135's figure is by notification date rather than onset date, so the onset curve does not add it (#644).
  SitRep 136's onset figure is added, after a reader fix that stops it dropping bars on tick columns (#1018), and SitRep 137 reprints it.
  The reader's weekly tick chain now steps over split and missing ticks, which leaves every earlier block unchanged.
- The onset curve adds SitRep 143 (4 October) and SitReps 144 and 145, which reprint its figure, after two reader fixes (#1106).
  A day between two outline columns of the same height is read again without the gridline skip when it reads below both and a washed column beside its tick shows fill but no outline, so 14 September reads 62 rather than 24.
  Inside the pink incomplete-data band a day whose columns disagree reads the level run of columns centred nearest it, so 30 September and 1 October read 23 and 7 rather than 31 and 15.
  A rebuild changes seven earlier cells in the band, after which none of their dates falls between consecutive vintages: 7 September in SitReps 118 to 120 (17, 26 and 24 to 9, 14 and 17), 129's 18 September (13 to 5) and 19 September in 130 to 132 (16, 16 and 27 to 2, 2 and 10).
  On onset dates more than 56 days before the report, SitRep 143 differs from the dashboard's 2 October snapshot by 0.38 cases a day and at most 5 (`scripts/compare_onset_sources.py`).
- The tick-column re-read above now also fires when the two bounding outlines differ in height.
  A day on a tick is read again, without the gridline skip, when every column's skipped run falls more than two counts short of its own unskipped run and that unskipped run reaches either outline (#1138).
  SitReps 150 and 151 still stay out of the onset curve.
  SitRep 150's 29 July reads 69 against 51 from day-grid drift rather than a tick-column break, and SitRep 151's larger render reads a phantom bar of 3 on 12 October, a day on which the figure draws no bar.
- The dashboard onset history reads the daily counts embedded in the page, since the INRB-UMIE dashboard draws its onset charts in the browser from 25 September (#1062).
  It adds the 2 October snapshot, the first since 23 September, and the earlier rows are unchanged.
  On the 23 September data, built both ways, the counts and the old chart reading agree on every row.
- The onset curve adds SitReps 139, 140 and 141 (30 September to 2 October), after three reader fixes (#1061).
  The weekly tick row leaves out the date labels' tops, which moved single ticks on these renders and shifted runs of days onto their neighbours.
  A washed bar on a tick column is read again without the gridline skip, capped at its outline columns.
  Past the last tick only dark outlines bound a day, and a day whose columns disagree is read from its centre column, so the last faded bars no longer repeat the bar before them.
  A rebuild changes six earlier cells, each towards its neighbouring vintages: SitRep 100's 17 August (0 to 15), 113's 2 September (22 to 16), 121's 9 September (22 to 9) and 128's 15 September (25 to 14), and adds 112's 2 September and 126's 16 September (2 each).
  SitRep 138 stays out, because its render loses the outline between the 15 and 16 June bars and 16 June reads 40 against 28 to 29 elsewhere.
- `data/observations.toml` carries per-health-zone confirmed cases and deaths to SitRep 154 (15 October), including Alimbongo (Nord-Kivu) from SitRep 141, scanned from Tableau 2 including the caption that drops `de santé` from SitRep 124, and `data/health_zones.csv` and `src/assets/health_zones.geojson` hold the zone boundaries (#779, #979, #980).
  Dakwa (Bas-Uélé), new at SitRep 147, has no polygon in the Ministry of Health health-zone map, so its case is carried in the Bas-Uélé unallocated row until the zone is mapped.
- `province_admissions_history` block, sparse by province, to SitRep 159 (20 October), and province beds raised to the rate-implied beds where the patients exceed a stale printed count (#958).
- Where a health zone's cumulative count falls, its increment takes the report's printed 24h figure for that zone rather than the clamped zero (#1161, resolves #750).
  The figures are read from Tableau 2 on the flagged zone-vintages only: 6 of the 8 case falls and 8 of the 9 death falls, with the three falls of 11 June predating the 24h columns.
  Only three of those figures are non-zero: Butembo's 4 cases and Bunia's 7 and Bambu's 4 deaths on 22 July.
  The death composition still leaves out the vintages with a zone fall, so the one change the health-zone fit sees is Butembo's 4 cases in the Nord-Kivu composition on 22 July.
  Fitted health-zone values change.

### Report

- Kath Sherratt and Samuel Brand move from the authors to the acknowledgements, as authors of versions 1.0.0 to 3.0.0 (#1176).
- The README, the About page and `CITATION.cff` ask users to cite this project and the INSP and WHO situation reports only; the prior work moves to the README's further references (#1176).
- The spatial hyperparameter pair plot against the prior moves from the province estimates to the province in-sample checks, where it replaces a pair plot of every province's reproduction number and case total.
- Tables with more than ten body rows are compact, scroll inside a box with a sticky header, and have a row filter and sortable columns.
  Sorting is numeric where a column holds numbers, by the first number in a cell such as "1.2 (0.8–1.9)" or "12%".
  Smaller tables, and every table without JavaScript, render as before.
  The site's theme entry extends the DocumenterVitepress default, which the docs build copies from the installed package.
- The province and health-zone in-sample pages follow each area's estimates across releases, as the national page does (#1174).
  The province page shows each province's reproduction number, confirmed cases and case-fatality ratio at every release, and the zone page the reproduction number and confirmed cases of the twelve zones with most cases.
  `scripts/score_releases.jl` collects them from each release's `province_estimates.csv` and `zone_estimates.csv` into `data/province/released_estimates.csv` and `data/zone/released_estimates.csv`, skipping a release without the table.
  The basename is already excluded from the fit hash, so the fit keys do not change, and neither do the fitted values.
- The health-zone overview and point prevalence tables list every zone, in place of the top twenty with every zone in a fold.
  The zone forecast table lists every zone, in place of the top fifteen.
  The figures still show the leading zones.
- The summaries at the top of the in-sample and forecast evaluation pages give their per-stream and per-province scores as a table rather than a bullet per row.
  The national in-sample table marks which streams are still reporting and replaces the folded calibration table further down that page.
  A value that was not scored reads n/a.
- Past province and health-zone forecasts against what was observed are shown only on the forecast evaluation pages, not also on the forecast pages.
  Each forecast page links to its evaluation section instead.
- The past province and health-zone forecasts are drawn as a grid of three columns, one panel per province stream or zone, rather than a single column.
- The dashboard map's detail draws the posterior predictive of the weekly confirmed cases and deaths over the observed bars, on by default with a toggle, and a new fit metric shades each area by where its latest week's count falls in that predictive (#1173).
  The province and national predictive is the joint's, split by the fitted province shares as the province in-sample page scores it.
  The zone predictive is the zone composition's for the cases, which splits each patch's observed count across its zones.
  The zones carry no deaths predictive, since the model drops the reattributed death vintages that the observed series keeps.
  The model and the fitted values do not change.
- The dashboard map has a date slider under its title that every metric follows, with a play button that steps it a week at a time (#1168).
  The reproduction number, the confirmed cases and deaths to date and over the past 7, 14 and 28 days, and the reported treatment-centre figures come from the map's time series on that date.
  The counts are whole weeks ending on the cut-off's weekday, and the total to date is the cut-off's total less the later weeks.
  The estimates without a series take the latest saved cut-off on or before the date, or stay at the cut-off when no earlier one is saved.
  The colour classes are the cut-off's at every date, and at the cut-off the map is unchanged.
  The detail charts show the last 4 or 8 weeks or the whole series, 8 weeks by default, with the reproduction number's axis fitted to the period shown and a rule on the map's date.
  The date logic sits in its own script with Node tests that pre-commit runs.
  The model and the fitted values do not change.
- The province and health-zone estimates report point prevalence at the cut-off: the people infected but not yet symptomatic and the people with symptoms who have not yet been detected, per 100,000 residents.
  A figure ranks the areas by the rate in the community.
  Each posterior draw gives its own prevalence from its daily infections and delays, and the methods give the calculation.
  The model and the fitted values do not change (#1119).
- A plot of each province's and health zone's confirmed cases over the past week against its reproduction number leads the province estimates, sits under the zone maps and is on the summary page (#1072, resolves #1054).
  Faint bars span the 90% credible interval of the reproduction number, and of the cases for the forecast, so an uncertain estimate draws a long bar rather than a precise dot.
  A faded triangle marks the week before and, for provinces, a hollow point the forecast week ahead.
  Fitted values do not change.
- The summary page keeps to the headline numbers, tables and figures, with one line pointing to the methods.
  It drops the abstract, which stays on the home page, and the method notes move to the methods page.
  Each table and figure that needs one has a caption giving what it shows and its interval, in place of the prose under it (#1118).
  The health-zone table ends with the number of zones that had a confirmed case over the past two weeks.
- The summary page has a province map of modelled infections to date and a compact province table of infections to date, the reproduction number at the cut-off and the latest week's confirmed cases.
- The summary page keeps the zone maps and the confirmed cases against the reproduction number by zone, and drops the zone forecast figure.
- The cases against reproduction number plot nudges apart the labels of nearby points and is drawn at the page width on the summary page.
- The health-zone estimates page drops the zone reproduction-number trajectories and the zone ranking figure.
  The table gives each zone's reproduction number in the ranking order, and the in-sample zone page keeps the zone trajectories against the frozen fit.
- The methods define the reproduction number in words and state the credible-interval convention and the sampler diagnostics.
- Every fit uses the headline joint's sampler settings, and the methods page states them (#1100).
  These are two chains of 1000 draws after 1000 warm-up steps, at a target acceptance of 0.80 and a tree depth of at most 10.
  The single-stream fits, the health-zone fits, the frozen re-fits and the scripts that fit outside the docs build take them from `joint_sampler_args()` in `docs/fits/registry.jl`, so a change there moves every fit.
  The single-stream fits ran 500 draws after 200 warm-up steps at 0.85, the single-population frozen re-fits the same at 0.90, and the health-zone fits 800 draws.
  Every fit cache key changes, so every fit refits.
  The single-stream and single-population frozen fits now take twice the draws and 5 times the warm-up, and the health-zone fits a quarter more draws, so each runs longer.
  The frozen re-fits also drop their target acceptance from 0.90 to 0.80, which takes larger steps and may give more divergences.
  The parameter-recovery fits drop their target acceptance from 0.85 to 0.80, and `scripts/zone_fit_report.jl` fits at these settings rather than 600 draws after 400 warm-up steps.
  `BVD_RECOVERY_SAMPLES`, `BVD_RECOVERY_WARMUP` and `BVD_RECOVERY_MAX_DEPTH` are removed, since the `BVD_JOINT_*` overrides now set the recovery fits too.
- The dashboard page keeps a short lead and links the methods and estimates pages, and the map's legend and detail column use short labels (resolves #1089).
- The map's summary, zone filter, window and R-source menus sit behind an Options disclosure that counts the settings in use, and its K menu shows only for the chance of K+ cases (resolves #1078).
  On a phone the metrics scroll in one strip, so the controls take four short rows rather than a screen.
- The map's summary menu shows only for the metrics with a 90% interval rather than sitting greyed out, and the Options control is hidden on the province layer when it has nothing to hold (#1078).
- The methods open with a model overview and three diagrams: the joint model's generative chain, its province patches coupled by importation, and what the health-zone model takes from the joint fit.
  The diagrams are TikZ sources rebuilt by `scripts/build_diagrams.sh`, and fitted values do not change (#1073).
- The methods score the confirmed positives as a beta-binomial with its intra-window correlation and prior, as the model does, not as a binomial (#1073).
- The health-zone methods are shorter and say plainly what the zone model takes from the joint model: sampled weekly patch infections and origin intensities, fixed delays and mean import odds, and inherited priors (resolves #1057).
- The outbreak size, reproduction number and basic reproduction number by past release move to the national in-sample checks, and the summary page links them (resolves #1058).
- The dashboard map shows confirmed cases or confirmed deaths for its forecast, to-date and weekly views, names the count in every label, and adds a view of the modelled, delay-adjusted case fatality ratio for provinces and the country (resolves #1053).
- The dashboard map gains a treatment-centre view by province: patients in isolation, beds and the share of beds in use, each as last reported, as modelled at the cut-off and as forecast a week ahead, with the reported series in the detail column.
  Health zones report no treatment figures, so the view opens the province layer.
  Admissions are not shown, since the observations carry them for the country only.
  Fitted values do not change (#1080).
- The dashboard map has a box that finds a health zone or province by name and zooms to it, and clicking a table row, or pressing Enter on it, does the same (#1079).
  This also gives a keyboard route to every area.
  Show national zooms back out to the whole map.
- In the narrow layout the dashboard map's legend sits under the map in two columns rather than covering most of it (#1079).
- The dashboard map has a compare menu beside its data date that sets an earlier cut-off's estimates beside the current ones: under each figure in the detail column, dashed in its reproduction number and weekly charts, and in the tooltips (#1114).
  The map keeps the current shading, and the menu shows only when the build carries an archive of earlier cut-offs.
- The overall fit diagnostics table on the National estimates page and the Summary dashboard gains the tail effective sample size (#1051).
  The health-zone model's diagnostics stay on the Health-zone estimates page, so the national page no longer needs the health-zone fit.
- The Province estimates page gains a table of the joint fit's province-level parameters (#1051).
- Two in-sample checks move from the estimates pages to the in-sample pages: the zone reproduction numbers against the fit a week earlier, and the latest onset figure against its posterior predictive by onset date.
  Fitted values do not change (resolves #1055).
- The report pages describe each figure and table in a caption beneath it rather than in the prose above it, and drop prose that repeats the methods, the limitations or another page (#1127).
  Fitted values do not change.
- The confirmed-cases and confirmed-deaths single-stream models are fitted at each of the three May frozen cut-offs and scored alongside the frozen joint (resolves #513).
  They are the only streams with truth to score from those cut-offs, so the frozen comparison of the joint against each stream's own model now covers every May cut-off rather than the one-week-back cut-off alone.
  Existing fitted values do not change.
- The methods page states every production prior, the per-stream dispersions, the onset-to-sample constraint and the 139-genome genetic bound, and its captions and limitations match the code (#1205).
- The write-up drops prose that repeats the methods page or another section, and development narrative (#1207).

### Infrastructure

- The depot cache prune keeps a running docs build's `docs-env` cache, so the later jobs load the compiled package from `list` rather than compiling it again (#1229).
- The zone parent extract is written beside the fit cache rather than into it, so a joint-type fit cache no longer carries an 86 MB copy nothing in the build reads (#1238).
- The cache prune also removes superseded fit caches, and pull-request fit caches while the repository is over budget, so main's fits are not evicted (#1236).
- The docs deploy waits on the health-zone pages, so a failed zone render skips the deploy (#1175).
- The docs fits save their chain to the cache as soon as sampling ends, so a fit that finishes near the job's time limit is kept if the job is then cancelled, and the re-run loads it rather than refitting.
- The docs build keeps its resolved manifest for ten days rather than three, so a re-run of failed jobs after a long fit can still pin it.
- The benchmark driver turns off Pkg's automatic precompilation, which under Julia 1.13.2 fails with "Unknown package" on indirect dependencies after AirspeedVelocity adds its own packages.
- The docs commit their own `docs/package.json`, which pins `@nolebase/vitepress-plugin-enhanced-readabilities` and `@nolebase/ui` to 2.18.2.
  Their 2.21 releases on 13 and 14 October 2026 require vitepress 2, so `npm install` failed on the DocumenterVitepress 0.3.6 template, which asks for `^2.18.2` alongside vitepress 1 (#1134).
- The formatter environment pins Runic to 1.11.1 again, matching the pre-commit hook, and Dependabot no longer proposes Runic bumps, which have to reformat the tree in the same commit.
- Each release carries all five tables the dashboard map reads, adding the zone time series and the province and national estimates and time series to the zone estimates it already carried (#1114).
  `scripts/archive_dashboard.jl` collects them from the newest release of each of the last 14 data cut-offs, and the deploy from `main` stages them under `zone_map/archive/` with an index, leaving them out of pull request previews and `site.zip`.
  Releases from before this change do not carry the tables and are left out.
- The per-fit job summary, the convergence gate report and each fit's diagnostics bundle give, per chain, the share of draws at the tree-depth cap, the mean acceptance statistic and the energy fraction of missing information beside the step size, so a fit that spends every draw at the cap is visible in CI (#1093, part of #1060).
  The cached CI headline joint fit `joint__71835cdb61145210` (SitRep 136) reaches the cap of 10 on every draw of both chains, at a step size of 0.0015, with mean acceptance 0.95 against its target of 0.80 and E-BFMI 0.84 and 0.81.
  Fitted values do not change.
- The joint-model fits, and the health-zone fits that take their warm-up, run 1000 warm-up steps where they ran 500 (#1109, part of #1060).
  In one CI build on SitRep 143 the headline joint reached R-hat 1.03 with bulk ESS 95, against 1.10 and 1.11 in main's last two builds, and took 2 h 53 min, about 35 minutes longer.
  `frozen_validation` still reached R-hat 1.09.
- Every fit in the docs build, the parameter-recovery fits and the health-zone scripts run 750 warm-up steps where they ran 1000 (#1193, part of #1186).
- Four slow test items that each built their own live-data `bvd_joint` sample `production_joint` instead, which the suite compiles anyway (#1005).
  The two-phase seeding test checks its identities on prior draws and takes one Mooncake gradient, rather than a NUTS fit of a model with no data.
  The gradient keeps the coverage job running the renewal and knot-interpolation rules, which the AD job tests but does not report coverage for.
  In the `coverage` job of run 38192361183 the five items took 486 s of the 70-minute run, 169 s of it the seeding fit.
  Run together locally with the province case-fatality item, which now reuses the same compiled model, the six take 437 s rather than 729 s.
- Each parameter-recovery seed uploads its per-parameter diagnostics ranked by R-hat and its per-chain sampler table, and the recovery report's per-seed table gives each chain's step size and the three parameters with the highest R-hat (#1088).
  An unconverged seed can then be traced to a parameter and to a stuck chain from the artifact.
  Fitted values do not change.
- The benchmark suite times the health-zone model and its kernels, on a synthetic zone dataset of 60 zones, 4 patches, 150 days and 95 vintages (#996).
  They run by default, the benchmark workflow's run included, and `BVD_BENCH_ZONE=false` leaves them out of a local run.
  The zone tests and the benchmark build that dataset from one shared fixture.
  The kernels take their inputs from the zone model's own draw construction, so they follow any change to the model.
- Test comments and the comments and docstrings of the report-side source drop filler, emphasis caps and development narrative (#1197).
- The repository docs, workflow comments, Taskfile descriptions and script comments drop filler, emphasis caps and development narrative (#1196).
  Fitted values do not change.

### Fixed

- Report-side docstrings and the counterfactual axis label match the code (#1208).
- The province and zone in-sample pages give their estimate-evolution sections their own anchors, so the links to the national section resolve again (follows #1174).
- The embedded dashboard map grows its frame to fit its page in the narrow layout, so the layer switch no longer scrolls out of reach inside the frame (resolves #1052).
- The onset forecast model no longer boxes its sampled scan scale inside the interval comprehension, so the boxed-captures check passes again.
- The test environment declares the Downloads and Base64 standard libraries the SitRep downloader loads, so its tests run under the sandboxed test runner.
- The national and province forecast summary tables show by default instead of being folded away behind their own dropdown (#1056).
- Two patch-model tests pinned values the SitRep 141 data moved past, and now check the property each was written for (#1065).
  The province positivity test asks that Ituri's positivity exceed Nord-Kivu's by more than binomial sampling noise, not by a factor of two.
  The seed-prior test brackets the Nord-Kivu share at the first province report, the level the seed sets, rather than the share over the whole window, which also carries the later rise.
  Fitted values do not change.
- The province bed and overview tables leave non-finite draws out of each cell and print "—" when none is finite, instead of failing; the province bed table test seeds its prior draws (#1086, resolves #1063).
- Admissions are uncensored in the fit and in the forecast (#918).
- The cut-off occupancy and bed shortfall are on the reported scale, the demand plus the reclassification offset (#640).
- Province occupancy is the national modelled occupancy split on the demand shares, the basis the likelihood and forecast use, so a province over its beds, as Nord-Kivu prints, shows its patients above the beds rather than a capped occupancy (#920).

## v3.0.0

Changes since v2.2.0.

A major version: the report gains a health-zone level below the provinces, with its own estimates, forecasts and evaluation.

### Performance

- A hand-written Mooncake rule differentiates the health-zone renewal (#779).
- The health-zone reports are binned into vintages by one fixed operator per delay, cutting the zone gradient by about 23% (#991).
- The health-zone correlation ridge is a scaled identity rather than a dense matrix, cutting the correlation factors' gradient by about 22% (#993).
- The health-zone renewal rule's forward and adjoint are about 14% faster (#992).

### Model

- The national bed capacity is a local linear trend on log capacity, so it can fall and its forecast continues the trend; `bed_capacity_walk_model`'s `innovation_prior` becomes `growth_sd_prior` and `growth_prior` (#1042, resolves #1016).
- The confirmed-deaths-only fit gates the death volume before the first confirmed-death vintage, carries suspected deaths through the joint's report-to-receipt delay and scores the daily suspected deaths, as the joint does (#1046).
- Onset dates before the outbreak's detection (the first export, 11 May) are ascertained at a sampled fraction of the later rate, so the early onset jump no longer makes $R_t$ spike in early May (#1034).
- The onset reporting walk $\gamma_t$ is zero up to the first digitised figure and moves only after it (#1013).
  Since #948 scores every onset date's first print, the walk had run from the earliest onset, 20 April, twelve weeks before the first figure, where no delay is observed and the walk traded against the baseline hazard.
  The delay deviations of the reporting hazard sum to zero, so $\eta_0$ is the mean logit hazard rather than trading against their mean (#1013).
  Fitted values change.
- The background and bed-capacity splits use sum-to-zero deviations in place of an Ituri reference (#971).
- A health-zone model splits each patch of the headline joint fit across the 63 health zones that have reported a confirmed case, melded in two stages on the joint's log weekly patch infections and fitted to the per-zone confirmed case and death compositions with gravity mixing and a distance-correlated deviation walk (#779).
- The health-zone fatality scale takes a tight prior of its own, an identifying assumption since two compositions leave three unknowns per zone (#779).
- The health-zone forecast is drawn from the zone model with `predict`, the shared quantity extended over the joint's forecast week and each draw splitting a random joint forecast draw's province totals over the zones (#779).
- The health-zone deviations are drawn on the sum-to-zero basis within each patch, as the province deviations are (#980).
- The health-zone meld also carries the joint's per-origin importation intensity, so each draw's between-patch arrivals follow its own trajectories and intensities rather than the posterior mean (#1011).
- The health-zone forecast reads the joint's own forecast arrivals past the cut-off rather than holding the cut-off import odds (#1014).

### Data

- The model cut-off advances to SitRep 136, 27 September.
  SitRep 135's figure is by notification date rather than onset date, so the onset curve does not add it (#644).
  SitRep 136's onset figure is added, after a reader fix that stops it dropping bars on tick columns (#1018).
- The onset reader reads the 14 May bar under the first-positive-result line from its outline, and the SitRep downloader fills reports the media listing lacks through their insp.cd posts (#1032, #1019).
- The province and health-zone blocks fill 1 July (SitRep 048) from the INRB-UMIE mirror, and the province blocks fill 26 July (SitRep 073) from its Tableau 2 zone rows; 16 June and 10 July stay out because the mirror does not reconcile with the national totals.
- `data/observations.toml` carries per-health-zone confirmed cases and deaths to SitRep 136 (27 September), scanned from Tableau 2 including the caption that drops `de santé` from SitRep 124, and `data/health_zones.csv` and `src/assets/health_zones.geojson` hold the zone boundaries (#779, #979, #980).
- The national bed capacity drops days on which a province holding at least 5% of the beds prints none, mostly Nord-Kivu (#1043).

### Report

- The zone reproduction-number figure labels its coloured bands as the zones and its dark line as the whole patch (#1026).
- The zone reproduction-number figure picks its panels by recent infections and marks zones whose R is from their province (#1031).
- The sensitivity page is split up: per-stream estimates, fit diagnostics and sensitivity re-fits move to the in-sample pages, the by-release estimates to the forecast evaluation, and the McCabe and Chamla comparisons to a new Comparisons page (#1024).
- The summary page has a table of the health zones with the most confirmed cases over the past two weeks (#1021).
- The methods describe the health-zone stage as one-way melding rather than a cut, and the limitations page has a health-zone section (#976).
- The health zones have estimates, forecasts, in-sample evaluation and forecast evaluation pages mirroring the province ones, with the in-sample page checking both the confirmed case and the confirmed death composition (#779).
- The zone map hatches zones whose R is from their province, not modelled separately, outlines the provinces, dates itself, offers the estimates as a CSV and puts every number in the popup, and the zone tables and ranking use the same phrase (#981).
- The zone pages give each zone's reproduction number, share of its patch, one-week forecast and probability of at least 1, 5, 10 and 20 cases, a table of quiet zones, maps and an interactive map (#779).
- The zone estimates page gives the report dates, the zone hyperparameters against their priors and the reproduction number from the zone stage against the joint's, and its diagnostics print no per-zone warnings (#978).
- The province and health-zone blocks are streams of the shared registry, so each page reports the currency of its own data (#779).
- The health-zone forecast and evaluation pages show past zone forecasts against what was reported and their scores across releases (#985).
- The summary dashboard shows the health-zone forecast bullets, the zone maps and the zone forecast figure (#977).
- The interactive map moves to its own Dashboard page after the summary and gains a province layer and a detail column for the clicked area (#1022).
- The methods give the importation and province-composition deviations their own symbols, drawn independently of the reproduction number deviations (#1010).
- The README, home page and About page link the draft paper as a work in progress (#1029).

### Infrastructure

- Each release archives the health-zone forecast draws as `zone_forecast.csv` (#982).
- `scripts/score_releases.jl` scores each release's zone forecast zone by zone into `data/zone/` (#983).
- A release whose zone scoring fails is counted in the scoring log (#986).
- The health-zone fit runs as a CI job after the joint fits it is melded from, and the convergence gate covers it (#779).
- The fit summary leaves out any quantity that is not finite in some draw (#779).
- Each fit uploads its diagnostics bundle and any parent extract as `fit-extras-<id>`, kept for 90 days (#779).
- With no recovery results, every listed seed is reported as unconverged rather than the report failing (#966).
- The Enzyme sweep leaves the quality job and runs only on request, with `enzyme_only`, since no fit uses the Enzyme backend (#967).
- The recovery seeds fit with two chains, the benchmark runs once and stops when its pull request closes, and the test matrix drops the cell the coverage job repeats (#1004).
- The path gates and the benchmark fetch only the commits they diff, so the gates finish within their timeout (#1028).
- `importation_from_kernel` is removed, since no model calls it (#1038).
- The `patch_infection_model` docstring points at `patch_infections` for the same-day importation transfer (#1038).

### Fixed

- The onset forecast's figure-total interval adds each figure's calibration error, with a scale drawn from a prior rather than fitted (#1045).
- The health-zone forecast refuses parent arrivals that stop short of the horizon (#1037).
- The Chamla comparison reads the observed confirmed total at 24 June from the history at that date, not the current cut-off total (#964).
- The derived gradient of `abscond_thinned_flows`, used without the Mooncake rules, passes zero-admission days their derivative (#968).
- The zone-ranking plot test matches the level-only legend label renamed in #981 (#997).

## v2.2.0

Changes since v2.1.0.

### Performance

- Hand-written reverse-mode rules for the daily convolution and renewal
  kernels (`convolve_delay`, `convolve_survival`, `convolve_pmf`,
  `interpolate_knots`, `renewal_infections`). Each is a loop over the daily
  grid, so left to the backend every iteration's intermediates reach the
  tape; the rules replace that with a closed-form adjoint of the same
  shape. The joint's gradient drops about 20%
  under Mooncake, the default backend, and the delay-heavy observation
  submodels rather more; the measurements are in #810. Each is a native
  `Mooncake.rrule!!` method on a declared primitive signature. Values are
  unchanged: each rule is checked against central differences and against
  the gradient of an unregistered clone of the same function body.
- Hand-written reverse-mode rules for the observation kernels: the abscond thinning of the treatment flows, the two-clock confirmation split, the occupancy balance and the onset-reporting tables (#837).
  The renewal rules now also fire on the matrix rows the per-patch model passes, and `patch_infections` has a rule of its own.
  Each kernel's gradient runs between 2.7 and 17 times faster than the backend's own derivation.
- An observed NegativeBinomial vector in `vintage_increments_model` and `censored_occupancy_model` is scored as one summed term with its own rule, rather than a `~` per count (#837).
  The two submodels' gradients run 1.2 to 1.9 times faster.
- New Mooncake rules for the onset, late-confirmed, composition and treatment kernels, and BLAS forms of the convolution and renewal kernels (#856).
- Observed vectors are scored through the public `NegBinomialVector`, `CensoredNegBinomialVector`, `StudentTVector`, `BetaBinomialVector` and `SplitCountVector`, each with a Mooncake rule on its `logpdf`, and a `missing` vector is sampled under one whole-vector key (#856).
- Quantities that only feed the report are computed only when `:=` values are recorded, so the gradient skips them (#856).
- Log densities and gradients match `main` to floating-point rounding, so the model is unchanged (#856).
- The fit cache key now covers `src/ad_rules.jl`, since a rule changes the floating-point gradients and so the sampled chain (#837).
  A change to the rules therefore forces a refit.
- Gradients are about 20% faster, from hand-written reverse-mode rules for the daily convolution and renewal kernels (#810).
  Values are unchanged.
- The precompile workload compiles the fit the report runs, so the headline joint fit's cold build drops from 1095 s to 292 s (#791).
- `euler_lotka_r` returns the converged Euler–Lotka root, with a Mooncake rule from the implicit function theorem (#902).
  The reported `r` moves by at most 2e-4.
- `r_to_R0` takes one `exp` rather than one per lag (#902).

### Model

- The province bed-capacity shares are centred on each province's modelled cumulative admissions to date, plus one admission, in place of population share (#945).
  The share is recomputed each day, so it moves with the admissions.
  The deviations from that centre stay partially pooled, now with `τ_cap ~ Normal⁺(0, 1)`.
  `province_capacity_share` becomes a daily matrix.
  `province_capacity_share_sd` exposes the pooling scale `τ_cap`.
  The background split keeps its partially pooled population centre.
- The importation kernel measures distance between province population centres, WorldPop-weighted over health zones, in place of capitals (#960).
- Each onset date in the reporting triangle is scored once: a level at its first print, then corrections while its delay is inside the support (#948).
  The fit sees the whole curve rather than the trailing four weeks.
  A date a figure does not plot is differenced against the last figure that did, rather than dropped.
  The onset-to-admission shape prior is `LogNormal(log(1.178), 0.25)` at its three sites, since a truncated Normal open to 0.01 admitted a mode at shape 0.05 once the complete curve was fitted in #884.
  Ascertainment stays anchored on the confirmed pipeline.
  Fitted values change.
- The generation-interval prior is on the Gamma mean and SD, `Normal⁺(15.3, 0.97)` and `Normal⁺(9.3, 1.0)`, each width the sampling error of the NEJM estimate from 92 pairs (#910).
  The implied 95% interval on the mean is 13.4–17.2 d, and the SD is no longer tied to the mean.
  Fitted values change.
- The clock growth-rate prior's log-SD is 0.30 rather than 0.40, a doubling time of 6.5–21.1 d at 95% (#926).
  The prior's 99th-percentile seed falls from about 2,000 to under 1,000 infections a day.
  Fitted values change.
- The generation-interval prior SDs are `α` 0.15 and `θ` 0.30, so the implied prior on the mean matches the NEJM 95% interval of 13.0–17.6 d (#909).
  Fitted values change.
- The provincial Rt deviation drift scale is sampled, `σ_drift ~ half-N(0, 0.05)`, with the Wishart factor giving only the covariance shape (#907).
  Fitted values change.
- The renewal depletes each province's resident population (2019 INS figures, as in `PROVINCE_POPULATIONS`), so neither a sampler proposal nor a forecast can run past it (#900).
  Fitted values change by under 1% while the outbreak is far below the population.
- The onset stream's read noise is one fitted SD per digitised read plus the rounding variance of an integer read, replacing the fixed pixel floor, the slack multiplier and the per-figure scan level (#881).
  Fitted values change.
- Every model takes a forecast horizon, runs past its cut-off and draws each stream's future counts as missing observations (#867).
  Fixing the future variables leaves the fitted density unchanged to within floating-point rounding, which the tests check on every composer and on the live patch joint.
- The provincial Rt deviations, importation intensities and ascertainment and severity multipliers are drawn on the `n - 1` sum-to-zero directions rather than as `n` draws then centred, with a Wishart prior on the Rt deviation covariance that province forecasts also use (#855).
  Fitted values change.
- The death analysed volume is no longer capped at the suspected-death pool (#820).
  `tau_death` is now specimens per suspected death and may exceed one.
  Fitted values change.
- The background case-fatality ratio prior is `Beta(2, 18)` rather than `Beta(2, 6)`, with mean 0.10 rather than 0.25 (#800).
  Fitted values change.
- The `:free` confirmed-positivity link and the `positivity_link` keyword are removed (#791).
  The link could not run, so every fit already used the composition link.
- The pooled background is set with `background_pooling = background_pooling_model` rather than `background_re = true` (#791).
  Results are unchanged.
- The per-province analysed-specimen volume is scored as a third composition, conditional on the national daily analysed total (#784).
  The modelled split is each patch's BVD suspects plus its share of the non-BVD background, a partially pooled simplex centred on population share (`background_split_model`).
  The BVD suspects carry the case composition's relative ascertainment, so the two compositions agree on how many of a patch's cases reach the laboratory.
  The testing fraction stays national and the per-province positives remain unfitted.
  The per-head testing covariate on the ascertainment prior is removed, with `province_testing_covariate` and the `province_testing_covariate` keyword, since the same laboratory series enters through this composition.
  Its coefficient was 0.05 (90% -0.14 to 0.31) in the 23 September CI joint fit on #784.
- Province isolation occupancy and bed counts enter the treatment-flow stream as splits of the printed sum of the provinces present each day (#784).
  The split is over per-patch bed demand, the national demand shared out by each patch's admissions through the stays, and static per-patch shares of the national capacity walk.
  Occupancy is split weekly on the uncapped demand and beds on the days a count changes; the national terms keep their likelihoods every day.
  The fit reports beds, demand, utilisation and shortfall by province at the cut-off.
- A pooled patch's occupancy or bed count is used on a day only when every member that has printed before prints that day, so a silent member is never read as an empty ward (#784).
- The province case-fatality contrast scale prior is half-normal with sd 0.1 rather than 0.3 (#784).
  At 0.3 the 23 September fits on #784 left the scale on its prior, with chains split between near zero and near 0.3.
  The fitted contrasts were within 15% of one, which the tighter prior covers at one standard deviation.

### Data

- The model cut-off advances to SitRep 134, 25 September.
  The onset curve adds SitRep 132.
  SitRep 133 and its reprint in 134 stay out until the reader reads 133's count scale correctly (#952).
- `province_isolation_history` and `province_bed_capacity_history` blocks, sparse by province, to SitRep 130 (#784).
  They are transcribed from the occupation tables to SitRep 080 and the per-province care prose from 081, with `scripts/scan_province_care.jl` and a blind second read reconciled against each other.
- The onset figure digitiser reads each bar's top as its outline rather than a colour-mask flood, calibrates the day grid by least squares over the tick chain and covers the axis from its start, so every figure that prints an n is read within 2.1% of it (#875).
- `scripts/audit_onset_curve.jl` checks the digitised onset curve against the figures' printed totals and between consecutive snapshots, and `data/onset_dashboard_history.csv` holds the INRB-UMIE dashboard's exact onset curves by vintage at national and province level (#875).

### Report

- Every forecast is drawn from the fitted model with `predict` rather than a hand-written projection (#867).
  The national forecast now carries the renewal, each stream's delays and ascertainment and its own likelihood past the cut-off.
  The province forecast splits each week of it by the fitted compositions, so the provinces add up to it.
  The province archive method is now `predict`, and only that method is scored.
- The National page shows a one-line fit verdict and a count of the streams still reporting, with the diagnostics and data currency tables in dropdowns (#868).
  The summary dashboard shows the same verdict.
- The onset snapshot nowcasts move to the national in-sample page, and the province case-fatality ratios to the Provinces page (#868).
  The in-sample pages open each section with a one-line subtitle.
- The Provinces page shows its summary figure and a table per province in place of the per-province bullets (#868).
- The province in-sample page scores each province's confirmed cases and deaths as counts, with the national total predicted rather than held at its observed value (#842).
  Its summary gives the count-scale coverage overall and per province.
- The offline `analysis.html` is gone (#839).
  Each release's `site.zip` now unpacks to `BVDOutbreakSize/<base>/` and carries a `README.txt` on serving it locally.
- Each province is projected a week ahead by its own renewal equation
  rather than a fixed share of the national forecast, and only these
  projections are archived and scored (#836).
  Both forecast pages open with summary bullets.
- Forecasts is split into a National and a Provinces page (#830).
- The Provinces forecast page plots each release's archived province forecasts against what each province went on to report (#835).
  The Provinces page shows the province split's credible intervals and,
  per province, a forecast histogram against its most recent observed week.
- The report is six pages rather than two, grouped in the navigation as
  Estimates (summary, national, provinces), Forecasts, Evaluation (in-sample,
  forecast) and Details (#782). Each renders as its own CI job from the same
  cached fits.
- The forecasts, the forecast evaluation and the sensitivity analyses each
  open on a national section and carry a by-province one, so a health-zone
  stratum has one place to go on each (#782). The forward forecast split by
  province previously had no heading and sat inside the national results.
- The in-sample checks are a page of their own: the posterior predictive
  checks, the stream calibration, the exports, the posterior correlations and
  the province composition checks (#782). The estimates pages keep the
  estimates and the prior-versus-posterior plots that qualify them.
- The McCabe comparison is a table in the methods, one row per component
  linking to the section that specifies it, rather than bullets in the
  framing (#782).
- The summary dashboard is shorter (#782). The fit diagnostics are behind a
  dropdown, and the per-province infections and parameter panels and the
  per-stream reproduction number are linked rather than repeated.
- The API reference is grouped into eleven pages following the order a fit
  runs in, and says which names are public and which are internal (#782).
  It was one undifferentiated `@autodocs` dump.
- The aim and origins and the limitations are pages of their own rather than
  dropdowns inside the analysis, and a new page carries the authors, the
  funding and the citation (#782).
- The methods are a page of their own under Details (#804).
  The National page was 3 825 lines with the methods taking lines 41 to 2230, so the results did not start until line 2231.
  The prior predictive check moves to the in-sample page, and its draws to the shared setup so every page overlays the same ones.
  The offline `analysis.html` carries both the methods and the national results.
- The National page opens with its own title and summary rather than a copy of the README front matter.
  It keeps the "Last updated" and "Data as of" dates at the top.
- The Provinces page opens the same way as the National page, with the "Last updated" and "Data as of" dates, and its links no longer call the National page "analysis".
  The front matter repeated the home page, and its contributing link was dead once the page moved into `estimates/`.
  The offline `analysis.html` still opens with the front matter, now rendered from `README.md` by `scripts/standalone_report.jl`.
- The summary dashboard opens with the abstract, read from `README.md`, and a short guide to where the estimates, forecasts, evaluation and methods are.
  It replaces a list of every other page, which still sent readers to the National page for the methods.
  It gains a "Last updated" date next to "Data as of", which is now written as "20 September 2026" rather than "2026-09-20" to match the home page.
- The Provinces page opens with bullets comparing the provinces (#832).
- The Provinces estimate page shows maps of infections to date, the reproduction number at the cut-off and relative case ascertainment by province. The Provinces forecast page maps next week's projected confirmed cases (#841).
  They give each province's share of infections, the range of the reproduction number and the probability each province is growing, the spread in case-fatality ratio and case ascertainment, and the share of infections imported between provinces, as 90% credible intervals.
  A detail section follows with each province's infections, reproduction number, case-fatality ratio and relative case ascertainment as 30%, 60% and 90% credible intervals.
  The per-province table sits behind a dropdown beneath it, and the point-estimate overview table is gone.
  Pair plots set the spatial hyperparameters and each province's parameters against a prior drawn from the patch model.
- The by-province tables move from the National page's summary to the Provinces page, and the summary dashboard's by-province block shows the comparison bullets (#832).
- The summary dashboard no longer shows the modelled against observed reported cases (#832).
  The evaluation pages carry that check.
- The contributing guide covers the project's conventions for code, tests, report pages, fit caches, prose, commits, news entries and CI (#828).
  It links to the home page for installing, running and updating the data rather than repeating it.
- Evaluation splits the in-sample checks and the forecast evaluation each into a National and a Provinces page, grouped in the navigation under In-sample and Forecast (#833).
  Each page opens with a summary: overall bullets, then a short block per stream or per province.
  The in-sample Provinces page adds a prior predictive check drawn from the four-patch model, per-province calibration of the case and death compositions, a posterior correlation heatmap, and predictive province totals against observed.
  The forecast Provinces page adds skill by horizon, the CRPS decomposition and skill by release for the province forecast scores.
- The report is split into pages, grouped in the navigation as Summary, Estimates (National, Provinces), Forecasts (National, Provinces), Evaluation (In-sample and Forecast, each National and Provinces), Details (Aim and origins, Methods, Limitations, Sensitivity), API and About (#782, #804, #830, #833).
- The province in-sample page scores each province's confirmed cases and deaths as counts, with coverage given overall and per province (#842).
- The report is split into pages, grouped in the navigation as Estimates (Summary, National, Provinces), Forecasts (National, Provinces), Evaluation (In-sample and Forecast, each National and Provinces), Details (Aim and origins, Methods, Limitations, Sensitivity), API and About (#782, #804, #830, #833).
  About carries a new page on the authors, funding and citation.
- The summary dashboard, National and Provinces pages open with their own summary and the "Last updated" and "Data as of" dates (#782, #822, #832).
  The summary dashboard is shorter, with the fit diagnostics behind a dropdown.
- The Provinces estimates page compares the provinces, maps infections, the reproduction number and case ascertainment, and gives each province's estimates as 30%, 60% and 90% credible intervals (#832, #841).
  Pair plots set each province's parameters against the prior.
- Each province is forecast a week ahead by its own renewal equation rather than as a share of the national forecast (#835, #836, #841).
  The Provinces forecast page maps next week's projected confirmed cases and plots past forecasts against what each province went on to report.
- The province evaluation pages add a prior predictive check, calibration of the case and death compositions, a posterior correlation heatmap, and forecast skill by horizon and by release (#833).
- The McCabe comparison is a table in the methods (#782).
- The API reference is grouped into eleven pages in the order a fit runs, and says which names are public (#782).
- Each release carries a `site.zip` that unpacks to a copy of the site to serve locally, replacing the offline `analysis.html` (#839).
- The contributing guide covers the project's conventions for code, tests, report pages, prose, commits, news entries and CI (#828).
- The in-sample Provinces page carries posterior predictive checks on the three province terms, and the Provinces estimates page a table of beds, demand, occupied beds, utilisation and shortfall by province (#784).
- The province forecast page opens with a table by province and bullets comparing the provinces, adds patients in isolation, isolation beds and the reproduction number to its figure, maps the forecast, and drops the dropdowns around each province (#784).
- The province forecast evaluation compares last week's forecast with what each province reported, per province and overall (#784).
- The per-province pair plots add the importation intensity and the export weight (#784).
- The summary dashboard gives the province comparison as a table with R at the cut-off for every province, and links each section to its estimates and forecast pages (#904).
- The Methods page describes the cryptic-phase seed $C_T$ the model uses in place of an initial infection count (#903).

### Fixed

- A generation-interval proposal whose mean overflows gives a density of `-Inf`, which the sampler rejects, instead of throwing a `DomainError` at a Gamma scale of zero (#956).
  The step-size search at the start of warm-up could hit this and crash a fit.
- A forecast count whose mean passes `typemax(Int)` saturates there instead of throwing `InexactError` (#897).
- Every other count draw saturates the same way, including the export totals, the late confirmed days and the province split (#905).
- A count at its censoring ceiling now has a Mooncake gradient, from a censored NegativeBinomial tail through `SpecialFunctions.beta_inc` (#856).
- `plot_pair` drops non-finite draws with a warning, such as `r = -Inf` from a prior draw that exhausts its pool (#912).
- The delay and tree-prior sensitivity re-fits are built from the headline's keywords, so they keep its provinces and in-care split and differ from it only in the delay or the common-ancestor date (#916).

### Infrastructure

- The Enzyme sweep runs the full joint in a subprocess of its own, and each of its two runs is killed past a wall-clock bound and recorded as broken (#950).
  On Julia 1.13.1 Enzyme's type analysis of the joint runs for hours rather than failing, which took the quality job past its 150-minute timeout on every run.
- The docs build fits the headline joint to three datasets it simulates itself and checks it recovers the values and the future that generated them (#882).
  A density check first confirms the simulated data reach the right streams.
  A failing recovery comments on a tracking issue on main and on the pull request.
- A recovery fit counts as converged at an R-hat up to 1.1 and a bulk ESS of at least 30, and a seed fails only when more truths miss their 99% interval than chance allows (#911).
- The parameter recovery checks the intervention effect (#928).
- Each parameter-recovery seed runs four chains, a seed that did not finish counts as unconverged, and the recovery tables sit in dropdowns (#954).
- `task smoke-joint` runs a short multi-chain fit of the headline joint at the production sampler settings and prints the diagnostics that decide a CI fit (#880).
- The contributing guide lists the issues most often flagged in review, to check before asking for one (#854).
- The hand-written rules are in `src/mooncake_rules.jl`, switched by the `mooncake_rules` preference, and each is checked with `test_rule` and timed against the package loaded with that preference off (#856).
- A test compares the production joint's log density and gradient with the rules loaded and with the `mooncake_rules` preference off, and property tests check the kernels the rules cover (#856).
- `convolve_survival` and `survival_weights` are removed (#856).
- Each report page loads only the fits and prior draws it reads, rather than every page loading all of them, and the render job log shows how long each load takes (#853).
- The headline joint fit and its no-patches control draw 1000 samples per chain, up from 800 (#838).
  This adds about 33 minutes to the joint fit job.
- `BVD_JOINT_MAX_DEPTH` overrides the joint fit's NUTS tree depth cap, which stays at 10 (#846, #865).
  Depth 12 took the joint fit past the fit job's 350-minute timeout.
- The headline joint and its no-patches control are cached per joint sampler setting, so a run with a `BVD_JOINT_*` override set no longer overwrites the production fit (#848).
- The one-week-back validation joint and the two sensitivity re-fits of the joint run at the headline's sampler budget, 1000 draws with 500 adaptation steps at a target acceptance of 0.80 (#887).
  They had run at 500 draws with 200 adaptation steps at 0.90, and came back with R-hat up to 1.11 and bulk ESS as low as 14 (#886).
- A release is cut by commenting `@release`, `@release minor` or `@release major` on any issue or pull request, and `task release-notes` prints the notes beforehand (#607, #767).
  The automatic version increment is gone.
- A version tag's documentation build waits for the `main` build of the same commit and reuses its fits (#765).
- The documentation build fails when the headline joint fit has not converged, and comments the verdict on the pull request (#764).
- A pull request builds the report, runs the tests and measures coverage only when it changes something they depend on (#776, #805).
- The CI fit cache key matches the key the fits use, so a change to files no fit reads no longer triggers a refit (#739).
- A scheduled workflow deletes superseded Julia depot caches, so they take less of the 10 GB Actions cache budget the fit caches share (#852).
  The documentation build's later jobs reuse the package image `list` compiled, rather than spending 13 to 16 minutes each compiling it again when their own depot cache has gone.
  The benchmark workflow's two arms share one depot cache, so a run no longer starts from an empty depot.
- One rule decides when a stream first and last reported, exported as `history_first_date`, `history_last_date` and the new `stream_first_date` (#817).
  Every date is unchanged.
- `task fetch-fits` downloads the fits from the latest documentation run, and a local build refuses to fit inline unless `BVD_FIT_STRICT=false` is set (#782).
  `task fit-all` uses every available thread.
- `task benchmark-compile` reports the cold AD compile cost per component (#791).
- The opt-in Enzyme backend differentiates every observation submodel and single-stream composer (#789).
  `bvd_joint` and `patch_infection_model` still fail under Enzyme.
- The report pages move from `docs/examples/` to `docs/pages/`, and `scripts/run.jl` runs all of them (#782).
- The release helper reads a Windows checkout with CRLF line endings (#792).
- `M_PRIOR_BASE`, `M_PRIOR_BASE_DATE` and `m_prior_centre` are removed (#800).
  Nothing used them once the renewal model replaced the integral model, and no fitted values change.
- `ChainRulesCore` is no longer a direct dependency (#808).

## v2.1.0

Changes since v2.0.0.

> **A note on the v2.0.0 fits.** Adding the daily new-suspect series back into the fit (#713) left the headline joint fit published with v2.0.0 failing to converge: the non-centred background walks funnel once the series runs to the cut-off.
> This release resolves it — the background and bed-capacity walks are sampled centred (#745, #743) and the `σ_bg` prior is widened (#740) — and every fit is refit from scratch.
> Raising the joint fit's effective sample size beyond that is still open work.
> Read the v2.0.0 fits, and the skill and interval quality measured on them, with that convergence failure in mind.

### Model

- The per-province confirmed composition pays the full onset-to-confirmation delay, the report and receipt pmfs convolved, as the national stream already did (#756).
  It previously stopped at the receipt leg, biasing the provincial split toward earlier days than the national total it conditions on.
- Provincial case-ascertainment priors carry per-head laboratory throughput, logged and centred across patches, with a sampled coefficient (#410).
  Ituri's 372 samples per 100k against Nord-Kivu's 104 was otherwise free to land in the provincial reproduction number.
  The per-province positives are not fitted; they are the differencing of the confirmed counts already scored.
- The suspected-case background walk is sampled in centred form (#745): the resumed daily new-suspect series makes the walk strongly informed and the non-centred form funnel, which is what stopped the joint fit mixing (#713).
- The shared background-walk innovation SD `σ_bg` has a half-normal prior of scale 0.3 rather than 0.1 (#740); the resumed series pulls the posterior to 0.17 to 0.22, about twice the old scale.
- The bed-capacity walk is sampled centred (#743).
  The two forms are the same distribution, so the estimates are unchanged and only the sampler geometry differs.
  Every fit-cache key changes, so the next build refits.
- Four configuration switches that no fit selected and four submodels that no fit can reach are removed (#754).
  Results are unchanged; the methods page drops the seeding dropdown.

### Report

- The fit diagnostics sit under the headline results and in the summary dashboard rather than in the methods section (#747).
- The sensitivity report gains a per-parameter fit-diagnostics section (#747): counts of parameters past an R-hat threshold, ranked worst-mixing parameters, mixing along the worst walks, divergences by chain, and the joint fit against each single-stream fit and the same fit a week earlier.
- The reduced-data-streams banner is gone from the README and the summary dashboard; the inclusion rules in `data/README.md` record the streams (#723).
- The per-province headline is a table per quantity rather than nested bullet lists (#724).
- Recovered is labelled recovered among confirmed, and the forecasts-versus-now overlay draws only the streams that carry a persistence baseline (#737).
- The frozen-fit evaluation reports skill by release as well as pooled, and scores each stream's own frozen fit alongside the joint (#742).
- The frozen-fit score tables carry the frozen joint alone, as the cross-release tables carry the joint alone, so a row is one model at one cut-off.
  The single-stream frozen fits stay in the figures, which compare the fits against each other.
- The by-horizon and by-cut-off score tables gain figures: the mean CRPS split into its width, its overprediction and its underprediction by horizon, and relative skill against the baseline cut-off by cut-off.
  Both tables run to hundreds of rows and were unreadable as numbers alone.
- The frozen forecasts-versus-now overlay draws the frozen joint and the baseline alone.
  A single-stream frozen fit exists at one cut-off only, so its series landed on top of the joint point beside it.
- The per-stream projected-trajectory figure crops to twice the joint fit's 90% upper bound, the crop the cut-off density figure beside it already used.
  The exports-only fit's band reaches the source population, which put every other stream on the baseline.
- The reproduction-number-by-release figures share a fixed axis at three, with intervals past it clamped and marked.
  The basic reproduction number keeps its own axis, its estimates sitting where that crop would cut them.
- The frozen evaluation drops the confirmed-death rows of the fourteen reconstructions cut between 16 July and 15 August 2026.
  The forecaster that built them predated projecting each stream from its own trajectory (#613, #706) and floored the stream at zero, so each carried a one-week median of exactly zero against an observed 250 to 370.
  The section now lists every scoring exclusion in one place, and the archive keeps the rows.
- An onset forecast window containing a vintage whose reread total falls is left unscored, the rule province windows holding a harmonisation-break day already follow.
  The digitised total falls on fourteen vintages, which a cumulative onset curve cannot do, and the scored truth is an increment between two vintages, so such a window charges the forecast for a reread.
  It bites hardest at the longer horizons: the frozen onset row keeps three of its twenty-nine windows and the cross-release row six of thirty-eight.
- A single-stream fit's forecast is overlaid on the validation and bed panels as a step outline over the joint's own histogram bins, reweighted to the joint's draw count.
  It was a kernel density on the density scale against an axis counting draws, which drew it flat along the floor of every panel whatever it said.

### Fixed

- The occupancy-offset forecast test scores both offsets on one set of prior draws rather than two independent samples (#725).
- The sensitivity page's stopped-streams chunk no longer renders an empty code block, and the province forecast test again catches the share column it guards (#736).
- Matched scoring keys on the made date as well as the release and horizon (#742).
  Frozen confirmed-death skill against the baseline moves from 3.18 to 1.76 and confirmed cases from 1.76 to 1.91; the cross-release tables do not move.
- The fit-cache digest covers every file under `data/` rather than `*.csv` only, so a data update that touched the manifest alone can no longer serve every fit from cache against the previous data (#738).
- Recovered is forecast, archived and scored again (#737), and the confirmed-deaths panel of the reproduction-number by-dataset figures draws its current-model reference band (#737).

### Infrastructure

- The AD benchmark times both revisions in one job on one machine (#763).
  Each revision used to get its own CI job, so every reported ratio divided one hosted runner's speed by another's, and that pool is heterogeneous by about a factor of two.
  Four pull requests that touched no differentiated source reported all sixteen log-density benchmarks moving together, by 1.37x, 0.61x, 0.78x and 0.98x, and `province_composition_model` ranged from 971 ns to 1.90 us across nine runs of equivalent code.
  AirspeedVelocity runs the two arms and `benchmark/ci/comment.jl` reports them, replacing `benchmark/compare.jl`.
  The workflow materialises both revisions as git worktrees and benchmarks them from those paths, because this repository declares a submodule and Pkg cannot check out a tree that does.
  Each arm runs its own suite, fixtures and benchmark environment, so a pull request's changes to the suite are exercised by that pull request.
  `task benchmark-pair` runs the same comparison locally.
- The benchmark comment measures its neutral band from the run rather than fixing it at 5% (#763).
  The band is the 90th percentile of the per-benchmark sample spread, floored at 2% and capped at 20%, and the comment states the number it measured.
  It also reports each benchmark's own spread and warns when every benchmark moves by one factor, which points at the environment rather than at the diff.
  That band is a lower bound: each revision is timed once, so the spread is dispersion within a revision's own samples rather than drift between the two.
- The benchmark comment drops AirspeedVelocity's package-load row (#763).
  BenchmarkTools runs a warmup evaluation before it samples and that warmup performs the load, so the in-process sample times a warm re-import.
  Further samples relaunch Julia and do measure a load, and the comment reports a minimum, so the warm sample always won: the row read 358 us at a spread of 103% for a package that depends on Turing.
- The benchmark workflow passes `cache-name` to `julia-actions/cache` rather than `key-prefix` (#763).
  `key-prefix` is not an input of that action, which warns and carries on, so the depot snapshot it was meant to pin never was.
- A push to `main` no longer cancels the run before it in the documentation, test and coverage workflows; only pull-request runs are superseded (#749).
  This is why the published site and results release went stale on 17 September.
- Closing or merging a pull request cancels the runs queued or in flight on its head branch (#751).
- One-off harnesses written at the repository root are ignored (#726).
- Julia code is formatted with Runic rather than JuliaFormatter (#744).
  The old compat string `"=2.12.0, 2.12"` was a union that pinned nothing; a quality test now checks the pin, and 121 files were reformatted.

### Dependencies

- The docs, test and scripts environments no longer carry compat entries for Julia standard libraries, and Dependabot no longer opens pull requests for them (#728).

## v2.0.0

Changes since v1.18.0

A major version: the headline model becomes spatial, so its parameter set is not the one v1 published.

> **Convergence warning.** The headline fits published with v2.0.0 failed to converge once the daily new-suspect series was added back to the fit (#713).
> This is resolved in v2.1.0; see the note there.

### Model

- The headline joint model is a meta-population over four patches: Ituri, Nord-Kivu, Haut-Uele, and one pooling Sud-Kivu, Tshopo, Bas-Uele and Sud Ubangi (#412, #664).
  One renewal equation per patch, coupled by importation, with every national stream fitted against the summed patches.
  `n_patches = 1` collapses it onto the single-population model, which is fitted as the `sens_no_patches` control.
- Provincial reproduction numbers are the national weekly-knot walk plus deviations that sum to zero, correlated across provinces and mean-reverting on a sampled half-life (#665).
  The national reproduction number is read back off the summed infections, so it is the force-weighted mean of the provincial values rather than the trend they pool toward.
- The split is identified by the confirmed deaths.
  Only the product of a province's incidence and its case-finding is observed, and the case-fatality ratio and death confirmation are national, so the death shares identify incidence and the case shares leave ascertainment as the residual.
  Both are scored as compositions conditional on the national total.
- Each province has its own case-fatality ratio, partially pooled, alongside a death confirmation pooled far more tightly, so a provincial excess of deaths over cases reads first as lethality (#667).
- Provinces are coupled by a gravity kernel: destination population over distance between provincial capitals, with each origin's total outflow held at the population-only value (#666).
- The importation intensity is per origin, partially pooled, and changes at detection on the ramp the reproduction number already uses.
- Ituri carries the whole cryptic seed and the other provinces are seeded by importation from it, so when a province first carries infections follows from the kernel rather than from a fitted fraction.
- The headline and its control run at 750 draws with 500 adaptation steps and a target acceptance of 0.80, measured against the fit job's 350-minute budget.
- `m` counts transmission generations rather than doublings (#672).
  `m` sets where the outbreak started, and the renewal needs a daily infection incidence to seed from.
  Counting doublings made the elapsed cryptic time `m · log2 / r`, so the origin date moved with the growth rate: the traced 25 January 2026 index death, 63 days before the renewal start, is 5.4 doublings at the prior median doubling of 11.7 days and 3.2 at the posterior's 19.9.
  Counting generations makes it `T = m · G`, with `G` the mean generation interval, which does not depend on `r`.
  The seed is then the daily incidence the cryptic phase reaches over that span, `C_T = exp(r · T)`, grown from one infection per day at the origin.
  `exponential_growth_model` takes the generation-interval PMF and exposes `G` alongside `τ`, `T` and `C_T`.
  The prior is `truncated(Normal(2.75, 1.2); lower = 0)`, which puts the origin in mid-February 2026 with 90% of its mass between mid-January and mid-March, and a 99th-percentile seed of about 150 infections per day.
  The traced 25 January index death then sits near the 87th percentile rather than at the centre: it is the earliest chain the field work reached, so it bounds the origin rather than dating it.
  `r` now enters the seed magnitude, which the doubling parameterisation kept out of it: an origin date and a daily incidence at that origin cannot both be fixed without the growth rate connecting them.
  The magnitude is referenced to the origin rather than the cut-off, so a larger `r` raises both the seed and `R0` and the two compound, rather than cancelling into the flat `R0` ridge a cut-off-referenced seed would open.
  It does not fix initialisation, so `ViablePrior` is retained.

### Data

- The province scans reach the current situation report: confirmed cases and deaths over 75 vintages ending 9 September, against 21 ending 9 July, and the laboratory series over 72 (#664).
  The scans are gated on the province rows summing exactly to the national totals on every date.
- Added per-province confirmed cases and deaths from Tableau 1, and per-province laboratory throughput from section 4.3, as `[province_confirmed_history]`, `[province_death_history]` and `[province_lab_daily_history]` (#412).
- The longer series narrows the signal that identifies provincial ascertainment: Nord-Kivu holds 16.4% of confirmed cases against 9% when the scans stopped in July, and provincial test positivity has converged.
- The daily new-suspect series resumes from 7 August, adding 38 days to 13 September after a freeze at 5 August (#708).
  The situation reports' alert-validation table is the pre-084 Tableau 3 transposed, and its validated-suspect columns reproduce the old table's own daily suspect total exactly on all 20 vintages that print both.
  SitRep 084 stays out: its Nord-Kivu row both validates and invalidates more alerts than the province received.
- The model cut-off advances to SitRep 122, 13 September (#709).
  Confirmed cases reach 7258 and confirmed deaths 3510.
  Every fitted stream's net change matches that report's own printed 24-hour figure, with no harmonisation anywhere in the run.

### Report

- Province-level results sit alongside the national ones rather than in a section of their own (#412).
- Added the reproduction number, modelled infections and imported infections by province over time, posterior predictive checks on both compositions, and a per-province summary figure.
- The summary reports each province's infections, reproduction number and case-fatality ratio, and the diagnostics table carries the no-patch control.
- The methods section carries the model's maths: the seeding, the renewal with importation, the national read-back, the gravity kernel and the per-origin intensity.
- The provincial forecast is a figure alongside the national ones, and each run writes `output/province_forecast.csv` so a release records the split it forecast.
  The sensitivity page scores the one-week-ahead forecast by province (#668).
  `scripts/score_releases.jl` scores that archive across releases against a persistence baseline, into `data/province_forecast_scores.csv`, and the sensitivity page tabulates it.
- The summary dashboard carries modelled infections by province and the per-province summary alongside the national figures.
- Each fit job reports its convergence diagnostics to the GitHub Actions run summary.
  A per-fit matrix job said nothing about the chain it produced, so whether a fit had converged only surfaced once the whole report was rendered.
  `docs/fits/one.jl` now writes the worst R-hat, the smallest bulk and tail effective sample sizes, the divergence count, and the median and 90% credible interval of the outbreak size and the reproduction number.
  It goes to the job summary and to the job log.
  A cache hit records that the fit was reused rather than refitted.
  `fit_diagnostics` carries the tail effective sample size alongside the bulk one to support this.

### Performance

- The province composition no longer boxes the locals its likelihood closure captures (#412).
- The joint gradient costs about 30% less.
  The onset reporting delay evaluated its hazard about 87,000 times per gradient and now evaluates it about 8,500, by walking the survival product once for both halves of the ratio and sharing one delay-CDF table across the anchor series and the moments.
  The treatment-centre cohort walk stops where the clinical-stay survival reaches zero rather than running to the start of the grid, and the two abscond flows share one recurrence.
- The draws move, the target does not.
  The log density is unchanged bit for bit, but reverse mode accumulates in a different order, so a fixed-seed chain no longer reproduces an earlier vintage draw for draw.
  Summaries agree within Monte Carlo error rather than exactly.
- The sampler budget sits in adaptation rather than in draws (#716).
  The headline patch fit returned 48 bulk and 39 tail effective samples at a worst R-hat of 1.07, against 256 and 203 at 1.02 for the single-population control on the same data through the same pipeline.
  Five times the effective sample from the same draw count places the limit at adaptation rather than at the draw count.
  The 500 adaptation steps and 750 draws are 1250 iterations, which the fit job's 350-minute budget covers.
- The onset digitisers reuse the vintages the scanned file already holds (#707).
  Both twins rebuilt `data/onset_curve_scanned.csv` from scratch on every run, walking the embedded figure pixel by pixel across all 55 vintages, though a data update adds one.
  Each run now opens a PDF only for the vintages the file is missing, and an incremental run and a full one write the same file.
  `--rebuild` still re-reads every vintage.

### Fixed

- The posterior predictive is generated from the model that was fitted (#412).
  `pp_joint` built `bvd_joint` without the patch arguments, so `n_patches` took its default of one and every stream's predictive replayed a four-patch chain through a single well-mixed population.
  Every stream driven by BVD cases came out short by the difference, while the background-driven ones were unaffected.
- NUTS chains no longer start on a prior tail they cannot recover from (#671).
  Each chain screens eight prior draws and starts at the first at or above that batch's median log joint density.
  A chain starting far into the tail never arrives, and nothing diverges, so the failure was silent.
  Pass `init = Turing.DynamicPPL.InitFromPrior()` for the old behaviour.
- The quality items run once in their own job rather than on every matrix cell.
  They do not vary by platform or Julia version, and carrying them on top of the whole suite took the Linux cell past its 150-minute ceiling.
- The documentation build pins the pkgimage targets, and rescores the released-estimate and forecast-scoring overlays once (#712).
  Of the 30 minutes the render step took, 23 went on installing dependencies and refreshing overlays rather than on rendering.
- The analysis report carries the abscond competing-risk maths, and the seeding docstrings are cut back to what they document.
  The occupancy section described the bed balance as unthinned clinical schedules plus an abscond outflow, which is the double-count the competing-risk thinning removed.
  It now states the thinned discharge flow and the confirmation-dependent abscond survival.
  `seed_at_renewal_start`, `abscond_thinned` and `abscond_thinned_flow` carried docstrings several times the length of their bodies, much of it arguing against the alternatives rather than describing the contract.
- Citations read as prose rather than as a numeric-style reference list.
  Sixteen sites wrote the author name and then cited it, so `McCabe et al. [mccabe2026](@cite)` rendered "McCabe et al. (McCabe and others, May 2026)".
  They use `@citet`, which renders the name once, as does one site that cited without naming the author.
  The month is dropped from the situation-report and preprint entries, where it showed inline and told a reader nothing, and the INSP situation reports cite as `INSP` rather than a 110-character pair of institution names, with the full names kept in the bibliography note.
  `docs/src/references.md` is untracked, since `make.jl` regenerates it on every build and `.gitignore` already lists it.
- The analysed volume is no longer capped below the modelled suspect inflow (#677).
  `confirmed_cases_model` built the laboratory volume as `τ_test · convolve_delay(suspected_daily, receipt_pmf)`.
  `τ_test` is a probability and the receipt kernel conserves mass, so that product could not exceed the suspect inflow.
  A sampled specimens-per-suspect factor `κ ~ LogNormal(0, 0.25)` now scales it, tracked as `specimens_per_suspect`.
  Repeat exclusion testing and swabbed community deaths put more specimens through the laboratory than suspects reported.
- Absconding no longer discharges patients the clinical exits have already discharged.
  `accumulate_occupancy` subtracts an abscond outflow from the occupied stock, while deaths and recoveries split `A_bvd` by `CFR_iso` and `1 - CFR_iso` and rule-outs take the whole of `A_bg`.
- The seeding docstrings now describe the model they document.
  `seed_at_renewal_start` called the seed a cumulative infection count where the code means the daily incidence on the renewal-start day, and `m_prior_centre`, `M_PRIOR_BASE` and `M_PRIOR_BASE_DATE` are consistent about serving the v1.3.0 integral backfill rather than the renewal fit.
- The Windows test cell no longer restores a depot it cannot load from.
  `cancel-in-progress` killed a `main` Windows cell part way through `Pkg`'s package installs, and `julia-actions/cache`'s `save-always` default saved that depot as the newest cache for the Windows restore key.
  `ColorVectorSpace` came back from it as a directory without its source, and `Pkg` skips downloading any package whose source path merely exists, so every later Windows job failed to precompile and saved the same depot again.
  The depot cache is now written only by jobs that finished, and the test workflow's cache key is bumped once to drop the depots saved before that.
- Citations render as author-year links again.
  DocumenterCitations 1.5 wraps each expanded citation in a `CitationSiteNode`, and the Vitepress writer has no method for it, so its catch-all printed the struct and dropped the link.
  Every citation on the built site read `(DocumenterCitations.CitationSiteNode("mccabe2026-cite-1"))`, and the surrounding paragraph was split around it.
  The docs environment now caps `DocumenterCitations` below 1.5, and dependabot skips that bump until the Vitepress writer handles the node.
- The non-BVD background anchor prior no longer truncates the level the data support.
  `background_walk_model`'s `λ_mu` carried a half-normal SD of 8, whose 95th percentile is 15.7 per day.
  Under that prior the joint posterior for `λ_mu` ran about 16 to 30, so the whole of it sat above that percentile and the prior, not the suspected-case data, set the anchor.
  The registry fits on this change are what say where the anchor settles once the ceiling is lifted.
  The SD is now 20, which puts the same posterior interval between the 58th and 87th percentiles.
  It stays a half-normal shrinking toward zero, so the background still cannot out-explain the outbreak signal on its own, and the pooling SD on the walk is unchanged.
  `λ_mu` anchors the start of the window rather than the level over it: the log-deviation is pinned to zero on the first knot, so the innovations carry the series from there.
  It is the post-ramp level exactly only at `σ_rw = 0`, since by the day the onset ramp completes the walk already carries part of its first innovation.
  The fitted background is far above it well before the cut-off, so this scale is not comparable to a mid-window level.
  The suspected-death background is the case background carried through the onset-to-death delay and scaled by a background CFR, so it widens by the same factor.
  The anchor is one of three prior-posterior conflicts the fitted background shows, alongside `σ_bg` near the top of its own prior and every innovation sharing a sign.
  Those together are the signature of a zero-mean walk carrying a systematic trend, which a wider anchor does not address.
- The docs and test environments no longer warn about the SHA compat entry on every resolve.
  `SHA = "0.7.0"` excluded the version of the standard library shipped with Julia, so Pkg ignored the entry and logged the mismatch on each run.
  Both environments now read `SHA = "0.7.0, 1"`.
- Each single-stream fit is forecast from its own fitted trajectory (#706).
  The single-stream fits were forecast by inverting their cumulative total under exponential growth, while the joint was forecast from its trajectory.
  That inversion collapses towards zero once the fitted growth rate is at or below zero, which is not what a stream still reporting daily is doing.
- Four comment-level claims that did not match the code are corrected (#710).
  The confirmed-positivity window contract is now stated rather than left to be inferred from the one path that happens to be safe.
  The confirmed-deaths assay sensitivity is named `s_test`, as the case model already names the same quantity.
  `forecast_stream`'s cumulative branch no longer adds the cut-off cumulative and takes it straight back off.
- The duplicated comments in `score_releases.jl` are trimmed (#714).

### Dependencies

- Compat bounds were updated across the package and the script environment (#696, #697, #698, #699, #700, #701).
  Several carried a meaningless `< 0.0.1` bound on a standard library.

## v1.18.0

Changes since v1.17.0

### Performance

- The observation models no longer box the locals their closures capture (#656).
  Four model bodies assigned a variable inside a branch or a loop and then captured it in a comprehension, which makes Julia hold it in a `Core.Box`.
  A boxed local is type-unstable at every use, and Mooncake answers type instability with a dictionary lookup per call site on every gradient evaluation.
  Assigning each name once leaves the log-density bit-identical and roughly halves the gradient on the joint fit, from about 21 ms to about 10 ms.
  `test/test_boxed_captures.jl` now fails if any method under `src/models/` carries a box, and the rule is recorded under "Closures in model code" in the [contributing guide](contributing.md).
  Three sites outside `src/models/`, in forecast replication and plotting, still carry the pattern, and are left alone because nothing there runs on the gradient path.

### Report

- The symptom-onset reporting-triangle panels are nowcasts rather than fits (#648).
  Each panel drew the expected count for the bar it was compared against, which does not condition on what that snapshot had already printed, so its interval was set by uncertainty in the onsets rather than by how much of the reporting delay had elapsed.
  Each panel now starts from the counts its own figure printed, adds only the reporting the fitted delay curve puts between that figure and the latest one covering each onset date, and puts the result through the measurement error a digitised bar carries.
  It is read against that latest reading, so the band and the point it is scored on are the same quantity.
  The single figure by onset date is unchanged, since it is read for the gap between the modelled onsets and what the figures carry, which is ascertainment.
- Seven references the text quoted by hand are now citations, so they reach the References page (#627).
  The onset-to-sample cohort, the `epidist` model behind it, the Wilson-Hilferty median, the RealStar assay and the three GeneXpert sources were all named in prose or given as a bare DOI, which left the assay sensitivities and the delay prior unsourced on the page.

### Data

- Advanced the model cut-off from SitRep 110 (1 September) to SitRep 115 (6 September) (#655).
  Confirmed cases reach 6686 and confirmed deaths 3226, with 1563 recovered and 819 in isolation.
  Every day's net confirmed-case and confirmed-death change matches that report's own printed 24h figure, with no harmonisation anywhere in the run.
  The treatment-centre flows and the daily suspected case and death series stay frozen, as they have since the reports dropped the tables that carried them.
- The ERVEBO ring and front-line-worker vaccination campaign is now tracked as a candidate signal (#651, #650).
  Eight rows backfill every numeric mention from its first appearance in SitRep 097 through SitRep 113, each double-read against the source report.
  The signal is not fitted, and SitReps 114 and 115 have not yet been read for it.

### Infrastructure

- Removed `forecast_vs_truth_trajectory`, which no code called.
  It scored a cumulative trajectory from the exponential-growth model's `r`, `expected_reports_T` and `k`, none of which the renewal model carries.

### Dependencies

- Turing 0.48 is allowed alongside 0.45, 0.46 and 0.47, in the package and in the Enzyme test environment (#652, #653).

## v1.17.0

Changes since v1.16.0

### Fixes

- The Python onset-curve digitiser no longer disagrees with the Julia reference (#594).
  Three off-by-one errors in the port's translation of the reference's 1-based ranges had put it 175 cells adrift over SitReps 083, 094-096 and 106-109.
  Rounding half to even is not translation-invariant, so bar windows rounded in the 0-based frame sat one column from the reference's.
  Both scripts now reproduce the committed onset CSV byte-identically across all 44 vintages, and no committed row changes.
- The symptom-onset reporting triangle now carries a per-scan level error (#507).
  A bar's height is read in pixels and converted with the axis scale that scan calibrated, so the absolute part of the digitisation error belongs to the bar and the multiplicative part is one number for the whole figure.
  Scoring that second part as independent per-cell noise got the spread right and the shape wrong: independent errors average out across a snapshot's cells, so the net correction each snapshot adds was predicted far too tightly, at 1 of 11 snapshots inside a nominal 50% interval while the 90% interval and the aggregate variance were both at nominal.
  The modelled level each cell differences now carries its own scan's multiplier, sampled rather than assumed, and the per-cell scale keeps counting and pixel noise alone.
  On a simulated reporting triangle this moves per-snapshot central coverage from 0.29 to 0.48 against a nominal 0.50, and 90% coverage from 0.69 to 0.89.
  The outbreak size and the recent reproduction number are unchanged by the term.
  `C_T` moves from 13022 to 12566 against a 95% interval about 12000 wide, and `R_T` from 1.009 to 0.976 against an interval width of 0.85.
  On the joint fit itself, per-snapshot central coverage moves from 8 of 30 to 17 of 30 against a nominal half.
  The reporting delay's calendar walk narrows from 0.49 to 0.11, so it had been absorbing per-scan level movement as reporting drift.
  The same term gives the fit somewhere to put a vintage that reprints at its predecessor's level, which previously could only be fitted by driving the reporting hazard towards zero at the delays that vintage covers.
- Bed forecasts are now scored against the occupancy the situation reports print.
  The projection carries the reclassification offset the model absorbs a change of reporting basis with, so it no longer sits above the series it is compared against.
  The persistence baseline drops a window spanning one of those basis changes, and the symptom-onset stream has a baseline for the first time.
  For an incident stream the baseline's step pool holds changes in the window total rather than the window's own count (#623, #612).

### Report

- The bed-occupancy panels read as occupancy rather than as counts of new events (#628).
  All three are census stocks but shared a flag with the per-day flows, so the vintage predictive plots labelled them "Daily count" and "New per vintage".
  A rising occupancy series under a new-events axis, among true incidence panels, reads as an accumulating total.
- The symptom-onset methods section now derives the digitisation error from how a bar is read rather than quoting a single per-scan percentage, and the reporting-delay summary table and pair plot carry the sampled per-scan level (#507).
  The recovered stream's description is also corrected: it still said the observed totals were 12 to 40 over 6-13 June, when the series now runs from 12 on 6 June to 1409 on 31 August over 81 vintages.
- The frozen validation fits no longer include the streams the situation reports have stopped updating (#611).
  Suspected cases and suspected deaths stopped reporting early, so their frozen fits scored a validation panel that had already gone quiet, 16 fits a build down from 18.
  The release-fit registry is hashed into every fit's cache key, so the next docs build refits the whole set once.

### Data

- Advanced the model cut-off from SitRep 108 (30 August) to SitRep 109 (31 August).
  Confirmed cases reach 6186 and confirmed deaths 3007.
  Sud-Kivu prints its first bed-capacity figure, 25 beds.
  The daily suspected case and death series and the seven treatment-centre streams stay frozen, as they have since the reports dropped the tables that carried them.
- Three scan-versus-mirror disagreements in the confirmed case and death history are settled against the situation-report PDFs (#624).
  The committed values are right in all three, so no fitted number changes.
  2026-08-08 is the mirror filing SitRep 085 under its publication date rather than its reporting date.
  2026-08-11 is SitRep 089's printed total of 4566 against its own province rows summing to 4567.
  2026-08-25 is a mirror transcription error, 2755 for a figure that reads 2744 in the headline, the total row and the province sum alike.
  The cross-check script now records each with both values, and fails on any disagreement it does not document or on an entry that stops reproducing.
  It no longer prints TOML regenerated from the mirror, which covers 86 of the 102 report dates the manifest holds.
- SitRep 090's mixed-direction harmonisation gets no break-date entry (#569).
  The gap is 2 cases and 3 deaths, smaller than the SitRep 065 precedent already left off that list.
- SitRep 098 stays out of the digitised onset curve, and the reason is now the measured one (#594).
  The render size is not what makes it read high.
  It is the only vintage embedded losslessly, and the fixed colour masks lose a bar-edge fringe to JPEG blur on every other one.
- The SitRep 102 to 103 date-alignment failure is not a misread axis tick on either vintage (#617).
  Both neighbouring pairs land cleanly on shift 0.
- The per-scan digitisation error on the onset curve is a per-vintage level, not a stationary error (#636).
  The colour masks are fixed thresholds, so how much of each bar survives them depends on how blurred its edges are, and a smaller render blurs more.
  Edge softness roughly doubles between SitRep 105 and 106 as the render halves in area, and the digitised total falls 214 on onset dates that can only accrue.
  The shift does not cancel in the between-vintage increments the reporting-delay hazard is fitted through.

### Infrastructure

- The onset-curve digitiser and the file it writes now have tests, including the date-alignment sweep and a parity check holding the Python port to the committed file (#629).
- The release rescore's hard failure is now permanent rather than a stopgap (#588).
  It used to fall back to the committed scoring tables when the rescore step failed, but that fallback would publish skill scores and validation figures against whatever truth series those tables were last written from, with nothing on the rendered page saying so.
  A failed rescore now fails the build outright, which a re-run of the job recovers from; a silent substitution was not detectable from the page at all.

## v1.16.0

Changes since v1.15.0

### Report

- The cross-release forecast scores, the forecast-versus-observed validation tables and the situation-report data tables stay tables on the page.
  A `DataFrame` is html-showable, so each one went into the page as a raw HTML block, and Documenter compiles a regex from every raw block's own text, which fails once a block passes PCRE's compiled-pattern limit.
  The scoring tables grow with every release and crossed it after v1.15.0, taking the docs build down with them.
  The stop-gap printed each table as a fixed-width block of text instead, which built but is not a table.
  They now go out as markdown tables, which carry no such limit.
  Float columns are rounded rather than printed to their full binary expansion, and numeric columns are right-aligned.

### Data

- Advanced the model cut-off from SitRep 102 (24 August) to SitRep 108 (30 August), six vintages.
  Confirmed cases reach 6100 and confirmed deaths 2950.
  Two health zones enter the case table at SitRep 104, Biena and Manguredjipa in Nord-Kivu, taking the affected count from 58 to 60 of 151.
  Bas-Uélé prints its first bed-capacity figure at SitRep 106.
  The daily suspected case and death series and the seven treatment-centre streams stay frozen, as they have since the reports dropped the tables that carried them.
- SitRep 107's isolation occupancy is excluded rather than recorded.
  Its page-1 tile reconciles exactly to the province prose, but only because Nord-Kivu is absent from that section altogether, having carried 236 the day before and 282 the day after.
  Bed capacity for the same date is kept, on the split already established at SitRep 085.
- The onset-curve digitiser reads SitRep 108.
  That vintage embeds its chart at a size no neighbour uses, which anti-aliased the axis border and the weekly ticks too light for the mask the digitiser reads dark pixels with.
  A looser mask now runs only where the strict one finds nothing, so every earlier vintage still digitises to the committed values.

### Dependencies

- Turing 0.47 is allowed alongside 0.45 and 0.46, in the package and in the Enzyme test environment.

## v1.15.0

Changes since v1.14.0

### Fixes

Five defects in the one-week-ahead forecast are corrected here.
All five affected the headline forecast in the published report, not only the evaluation, so skill numbers from earlier releases were measured against a forecaster carrying them.
That is why 90% coverage sat at 1.00 at nearly every stream and horizon against a nominal 0.90.

- Each observed count stream now projects from its own cumulative trajectory.
  `cumulative_reports` and `cumulative_deaths_total` were named by the forecast and by the stream registry but defined in no model, so reported cases, suspected deaths and confirmed deaths all fell back to inverting the cumulative total under exponential growth.
  That inversion collapses towards zero once the fitted growth rate is at or below zero, and on one cached fit gave a median 0.55 confirmed deaths per day against an observed 17.
- The confirmed-death forecast is no longer capped at the cumulative suspected deaths.
  The model does impose a thinning, but per day and on the latent pool, before positivity scales it down.
  The forecast capped a different quantity against a reported headline that froze at 246 on 26 May while confirmed deaths passed 246 on 19 June, clamping the forecast below its own origin and flooring the new count at zero in most draws.
- Each stream is replicated through its own dispersion rather than the population mean.
  The per-stream forecaster already used the right one, so the two disagreed for the same model on the same stream.
- The observation replicate accumulates day by day rather than in one draw on the horizon total.
  The dispersion is fitted against single-day counts and short vintage increments, so carrying it on the summed mean inflated the overdispersion term by roughly the length of the horizon.
- The reproduction number continues its fitted walk past the cut-off.
  The forecast repeated the last sampled innovation as a fixed daily slope for the whole horizon, so the spread in log-`R_t` grew with the horizon rather than with its square root, putting the four-week reproduction number between 0.245 and 14.9.
  It now draws fresh weekly innovations at the fitted step scale and interpolates between them, as the walk is built in the first place.

The forecast validation is corrected with them.

- A retrospective harmonisation now comes out of the cumulative truth as well as the new-count truth.
  A projection cannot contain an administrative reattachment, so leaving it in the truth scored the forecast against something it could not produce.
  This is a no-op at the current cut-off and bites whenever a break day falls inside a validation week.

### Report

- The joint posterior predictive checks are split by whether a stream is still reported, cumulative then per-vintage within each group, and the vintage axes tick weekly rather than crowding as the outbreak runs on.
- The forecast is validated only against streams the situation reports still update.
  Reported cases and suspected deaths stopped on 26 May, so their new-count truth was a guaranteed zero and the figure was scoring a forecast against an unmoving series, which the release scoring already withheld.
  They are still drawn, in their own figure, as a projection rather than a validation.
- The sensitivity page said the confirmed new-count rows keep any retrospective harmonisation step.
  The code has subtracted it since the break-day correction was consolidated.

### Data

- Advanced the model cut-off from SitRep 100 (22 August) to SitRep 102 (24 August).
  Both are clean days, with the cumulative case and death increments equal to the printed 24h gross.
  Bas-Uélé prints its first traveller count at SitRep 102.

### Infrastructure

- The docs-preview cleanup collects previews that land after the pull request closes.
  The close-triggered job assumed the preview existed by then, but the docs build is fanned across runners and publishes hours later, so it found nothing and exited green every time, leaving two hundred preview directories against three open pull requests.
  A nightly sweep now drops every preview directory with no open pull request behind it, and refuses to run when the pull-request listing fails.

### Known issues

- The release comparison mixes two forecast constructions.
  Every row in it is reconstructed by running each release tag's own code, so the historical rows keep the defects corrected above and cannot be regenerated without rewriting what those tags would have produced.
  Read a change in forecast width across this release as a change in the code rather than in the outbreak.
- The automatic version increment is wedged by a stale branch and skips silently on every push, so `Project.toml` does not advance on its own (#607).

## v1.14.0

Changes since v1.13.2

### Data

- Advanced the model cut-off from SitRep 089 (11 August) to SitRep 100 (22 August).
  The reports returned to their full-length format at SitRep 090 after five vintages of the shorter "MVEBDB" brief, restoring the laboratory, point-of-entry and continuity-of-care sections.
  The confirmed-case and confirmed-death series, recoveries, isolation occupancy, bed capacity and the 24h analysed volume all advance with them, and the symptom-onset curve is digitised for each new vintage that carries a fresh figure.
  The daily new-suspected-case count stays frozen at 5 August and the treatment-centre patient-movement series at 2 August.
- A sixth province, Bas-Uélé, records its first confirmed case at SitRep 090 (ZS Buta).
  No isolation, occupancy or laboratory figures are printed for it in any vintage, so it contributes zero to every per-province stream, following the convention already in place for a non-reporting province.
- The 17 August point was recorded from the INRB-UMIE mirror alone while INSP had published nothing beyond SitRep 093, verified against its posts and media endpoints rather than inferred from a failed fetch.
  Publication has since resumed and every stream is scanned from the reports again.
  `scripts/check_new_sitreps.jl` reports how far the mirror leads insp.cd, so a mirror-only point stays visible rather than silently absorbed.
- `candidate_signals.csv` gains a `province` column and holds one row per signal per vintage per province, replacing the national figure that was a hand-made sum over whichever provinces happened to print a count.
  A province the report is silent on now gets no row, which distinguishes it from a printed zero.
  `province = Ensemble` marks a national figure the report prints itself.
  Coverage changes are now readable from the data rather than only from the prose in `source_note`: SitRep 069, for example, gives Ituri and Nord-Kivu for `eds_death_alerts` but Ituri alone for `eds_investigations_performed`.
- Corrected SitRep 089's `eds_investigations_performed`, whose national value of 107 included the 15 CTE EDS its own note recorded as excluded.
  The per-province rows carry community-alert EDS only and sum to 92.

### Fixes

- The still-expected-deaths density no longer extends below zero.
  The draws were never negative; the kernel density spread mass past the smallest draw, putting a tail on the impossible side of the bound.
  The axis now stops at the bound, as the count and CFR panels already did.
  The same applies to the projected-total panel, which had been drawn crossing left of the observed-deaths rule.
- The forecast reproduction-number density stops at zero, the same bound already applied to the still-expected-deaths and projected-total densities.
  A posterior sitting close to zero picks up a tail on the impossible side from the kernel.
- The posterior outbreak age on the tree-prior sensitivity figure stops at zero for the same reason.
  An age in days cannot be negative, and that figure renders in every published build.
- The doubling-time interval is the image of the growth rate's interval rather than the quantiles of its own draws, which bounded nothing once the posterior for the growth rate spanned zero and reported a range of -306 to 301 days.
  The row now runs from the fastest decline, through the zero-growth pole, to the fastest growth, and is ordered by growth rate rather than by value.
  The narrative summary carried the same fault and is fixed with it.
- The joint model's score tables show the joint model alone.
  Every fit was rendered as a row, so each stream's individual fit appeared twice, once in the headline table and again in the section built for it.
  A frozen fit, which is the joint model refit at an earlier cut-off, was also read as an individual fit rather than a joint one.
- The persistence baseline is withheld where its own window is not covered by the vintage's reporting, rather than scored from a degenerate centre.
  An uncovered window let the centre saturate at the whole cumulative to the made date, or collapse to a point mass at zero, and either flattered the fits it was compared against.
  A test now pins that the baseline sees nothing after the date it is made on, and fails under three deliberate leaks.
- The in-report forecast validation subtracts a retrospective harmonisation from its new-count truth, as the release scoring already did.
  A frozen cut-off sitting before a listed break day and a current cut-off after it put records into the confirmed truth that were never notified that week.
  The cumulative rows are unchanged, the harmonisation being genuinely part of the reported total.

### Infrastructure

- The macOS test cell runs the platform-sensitive items only.
  It was the one cell skipping nothing, so it re-ran the sampling fits and the quality checks on the slowest runner, never finished, and was cancelled at GitHub's six-hour ceiling on every run.
  It now completes in about twelve minutes.
  The job also carries a timeout below that ceiling, so a stall reports as a failure rather than as a cancellation hours later.
- The automatic version increment deletes its branch and warns when GitHub refuses the pull request it opens, rather than leaving the branch behind.
  A leftover branch tripped the increment's own already-exists guard on every later push, so the first failure was loud and the rest were silent.
- Turing's compat bound admits 0.46.

### Documentation

- Rewrote the reduced-data-streams warning in the README and the summary page.
  The situation reports returned to their full format on 12 August, so the note now covers only what stayed frozen: the daily new-suspected-case count and the treatment-centre patient-movement series.
- Rewrote the abstract around the situation reports and the data they publish rather than a list of streams, in the wording the analysis report itself uses.
  It now covers the digitised symptom-onset curve and the recoveries, which the earlier text left out, and says that each release projects each DRC stream a week ahead and scores those forecasts against later data and a persistence baseline.
- A newly spotted surveillance signal now goes to an issue rather than a row in `data/README.md`'s scan table.
  The table is a short index, and rows added to it on a data update had to be reverted; the values still accumulate in `candidate_signals.csv` on the same pull request either way.
- The docs deploy job serialises on the `gh-pages` ref it writes to.
  The workflow's own concurrency group is keyed on the source branch, so two pull requests publishing previews at once raced and the loser's push was rejected.
- Gave one display block each to the tested BVD share and the positivity, the cumulative infections and the completed-detection-delay term, and the daily export intensity and its running sum, finishing the one-quantity-per-block pass.
  The export-death prevalence gets its own block rather than an inline definition.
- Split the death-pool BVD share and the assay positivity built on it into a display block each, matching the confirmed-case pipeline.
- Cut the symptom-onset reporting-delay methods section and its results text to the length and shape the other observation modules carry.
  The model definition, the priors and the limitations all remain.
  The identifiability discussion is condensed, and the prose runs one sentence per line like the rest of the document.

## v1.13.2

Changes since v1.13.1

### Data

- Advanced the model cut-off from SitRep 082 (4 August) to SitRep 089 (11 August): added SitReps 083-089, advancing the confirmed-case and confirmed-death series and the recovered, isolation-occupancy and 24h laboratory-analysed streams, and digitising the symptom-onset curve vintages restored from SitRep 087 (the 084-086 brief-format reports carry a different, notification-week chart and so contribute no onset snapshot).
- From SitRep 084 (6 August) the INSP switched to a shorter "MVEBDB" brief format that no longer publishes the daily new-suspected-case stream (`suspected_daily_history` freezes at SitRep 083) or the treatment-centre patient-movement streams (frozen at SitRep 080), so the fit now depends on just the confirmed-case, confirmed-death, recovered and isolation streams rather than the full surveillance suite.
  The README and report carry a warning to this effect; see the inclusion rules in `data/README.md`.

## v1.13.1

Changes since v1.13.0

### Data

- Advanced the model cut-off from SitRep 081 (3 August) to SitRep 082 (4 August): added SitRep 082 and the missing 3 August (SitRep 081) confirmed-case / confirmed-death cumulative points that the previous data update left at 2 August, and fixed the SitRep 081 onset-curve digitisation (the x-axis tick detection had undercounted that figure to −54%; the fix brings it inside the noise band) so both the 3 and 4 August onset snapshots are now included.

## v1.13.0

Changes since v1.12.0

### Data

- Advanced the model cut-off from SitRep 079 (1 August) to SitRep 081 (3 August): added SitRep 080 (2 August) and SitRep 081 (3 August) (#557).

### Model

- Widened the growth-rate `r` prior (eq 9) to `LogNormal(log(log 2 / 11.7), 0.40)`, a doubling time of 5.3--25.6 d at 95%.
  The centre still matches the BEAST X reanalysis of 139 BDBV genomes [mbalaplacide2026](@cite), which reports an Exponential-growth doubling time of 11.7 d (95% HPD 6.8--17.5).
  That HPD is conditional on a single-rate coalescent.
  This is the assumption the Mongbwalu field epidemiology contradicts [kupferschmidt2026](@cite), the same evidence behind the `m` change in v1.12.0.
  An independent reanalysis of the earlier genomes puts the doubling time at 15.2--24.5 d [cuomodannenburg2026](@cite), which the old spread largely excluded.
- Corrected the growth-rate citation in the `rt_walk_model` docstring, which still named a generic 20 d molecular-clock estimate the model no longer uses.
- Fitted the digitised symptom-onset reporting triangle as a stream (`onset_reporting_model`), scored on its between-vintage increments through a discrete reporting-delay hazard that is nonparametric over the delay and drifts over calendar time.
  The loader collapses reprinted vintage figures by exact value equality, filters to the manifest cut-off, and builds between-vintage increment cells over a trailing 28-day window.
  Fitted by `bvd_joint` alongside every other stream and by a new `onsets_only_model` single-stream composer.
- Gave the onset stream an explicit ascertainment.
  The reporting hazard is normalised to reach one, so it carries the delay shape alone, and ascertainment is a separate level anchored on the confirmed pipeline's `p_drc · τ_test · positivity` averaged over the delay PMF, with a logit-scale offset and a slow walk over onset date.
  `onsets_only_model` falls back to a constant 0.15 anchor.
- Added a symptom-onset nowcast and forecast (`forecast_onsets`), splitting the coming week's new onset reports into the part arising from onsets that have already happened but are not yet reported (`onset_reports_backfill`) and the part from onsets that have not yet happened (`onset_reports_future`).
  `cumulative_onsets` moved from `bvd_joint` to the shared `_latent` submodel so every composer carries it.
  The reported increment is scored across releases as the `onset reports` stream.

### Fixes

- Widened the onset calendar-walk prior so it can follow reporting drift (#530).
- Bound the observation-scale slack below at one, preventing a fitted scale below the measurement floor from outvoting other streams in the joint fit.
- Fall back to four degrees of freedom on a degenerate Student-t nu argument instead of producing a Cauchy likelihood with no mean or variance.

### Documentation and infrastructure

- The analysis prose stated the confirmation-process sensitivity prior as `Beta(10, 1.76)` where `test_sensitivity_model` samples `Beta(38, 2)`, and gave the wrong rationale for it.
  Both the number and the rationale are corrected (#548).
- The analysis prose stated a 15-day TMRCA censoring SD where the model uses 16.
  Corrected to match the code (#548).
- `plot_rt`, `plot_cumulative_trajectories` and the single-stream overlay (`plot_stream_trajectories`) each drew a 50%-width credible band while an inline comment and docstring described it as part of a 30/60/90% ribbon trio.
  All three now compute a genuine 30/60/90% ribbon and drop the unused median-line description, so the figure and its documentation agree.
- `docs/src/contributing.md` documented an abstract-marker mechanism (`<!-- ABSTRACT:START/END -->`) that does not exist in `README.md` (the real marker is `<!-- SHARED:END -->`), eleven integrator, submodel and composer function names that do not exist in `src/`, two integration constants that do not exist either, and a surveillance dispersion prior of `truncated(Normal(0, 1); lower = 0)` where the code uses `truncated(Normal(0.6, 0.2); lower = 0)`.
  Rewrote the repository layout, running-and-testing and model-architecture sections against the current code and `Taskfile.yml`.
- Reflowed every write-up page, comment and docstring to the repository's prose rules: one sentence per line, shorter sentences, no run-ons, no restated points, no development history, and no code identifiers inside narrative prose.
- Removed emphasis-caps and issue and pull request references from `src/`, `test/`, `scripts/` and the report pages.
  That history now lives here instead.
- Added a carve-out to the no-issue-numbers rule in `contributing.md`.
  An issue number may stay where it is the provenance record for a still-open decision, rather than an account of what changed.
- Removed `predict_committed` and its three helpers from `src/counterfactual.jl`.
  They called `delay_convolution` and `DEATH_INTEGRAL_ALG`, neither of which is defined anywhere in `src/`, left behind by the rename to `convolve_delay` in `renewal.jl`.
  Nothing referenced them, so removing them changes nothing (#545).
- Removed eight unused one-off scripts.
  `scripts/Project.toml` gained a missing `Base64` dependency, and `scripts/README.md` now documents which Julia project each script needs.
- Removed the `notes/` folder, including the prose style guide the rules were derived from, which now lives in `contributing.md`.
  Its remaining open items are filed as issues #544 to #549.
- Added `AGENTS.md`, pointing at `README.md`, `contributing.md` and `scripts/README.md`, so a session starts with the rules in context.

## v1.12.0

Changes since v1.11.0

### Model

- Widened and shifted the prior on the cryptic-phase doubling count `m`, from `truncated(Normal(3, 3); lower = 0)` to `truncated(Normal(5, 4); lower = 0)`.
  Field epidemiology in Mongbwalu traced a sustained transmission chain to a death on 25 January 2026, with 500+ suspected cases between mid-January and mid-May [kupferschmidt2026](@cite), and the genetic TMRCA [mbalaplacide2026](@cite) is a lower bound on the outbreak age consistent with an origin that early.
  The new centre places the implied prior on the outbreak origin at the end of January (at the central 11.7-day doubling, `m = 5` gives a cryptic duration of ~58.5 d, i.e. an origin around 30 January), with the wider SD letting the data and the genetic seeding bound pull it earlier or later (#533).
  The main fit's `m` prior is now set directly in `exponential_growth_model`; the backfill's advancing centre (`m_prior_centre`) is unchanged and tracked separately by #534.
- Corrected the growth-rate `r` prior prose (eq 9) to match the code and its actual source: the BEAST X reanalysis of 139 BDBV genomes [mbalaplacide2026](@cite) reports an Exponential-growth doubling time of 11.7 d (95% HPD 6.8--17.5), so the prior is `LogNormal(log(log 2 / 11.7), 0.28)`.
  The text had previously described an older, generic 20 d estimate that the model no longer uses.

## v1.11.0

Changes since v1.10.0

- Updated data processing and added digitised onset data
- Updated forecast evalaution but this remains highly experimental
- Added break days for confirmed cases and deaths due to a data harmoisation adding backdated data.

## v1.10.0

Changes since v1.9.0.

### Data

- Advanced the model cut-off from SitRep 055 (8 July) to **SitRep 064 (17 July 2026)** across four batches: SitReps 056–057 (9–10 July), SitRep 058 (11 July), SitReps 059–061 (12–14 July, from the INSP source), and SitReps 062–064 (15–17 July, stepping over the unpublished 063).
  `as_of_date` → `2026-07-17`.
  Every fitted stream (confirmed cases/deaths, daily new-suspects, occupancy, bed capacity, recovered, 24h analysed, Tableau 6 treatment flows) is extended through each batch.
- Captured symptom-onset epidemic curves from the DHIS2 line list published in the analytique SitRep figures (059–062, 064).
  Digitised via `scripts/digitize_onset_curve.jl` (Julia) and a byte-identical Python port, and recorded as `data/onset_curve_scanned.csv`.
  Fitted as a stream, see Model below.
- Re-ran the confirmed/suspect in-care occupancy split on the resumed Tableau 7 data (SitReps 052–055), extending `treatment_confirmed_incare_history` and `treatment_suspect_incare_history` through 8 July (#413, revisits #373).
- Added `scripts/check_new_sitreps.jl` to detect stale manifests by comparing published INSP SitReps against the latest recorded vintage.

### Model

- Made the digitised symptom-onset reporting triangle a fitted stream (`onset_reporting_model`), scored on its between-vintage increments through a discrete reporting-delay hazard that is nonparametric over the delay and drifts over calendar time.
  Fitted by `bvd_joint` alongside every other stream and by a new `onsets_only_model` single-stream composer.
  The snapshot figure is a posterior predictive, so its band carries the measurement error the likelihood gives a digitised bar.

- Gave that stream an explicit ascertainment.
  The reporting hazard is normalised to reach one, so it carries the delay shape alone, and ascertainment is a separate level.
  It is anchored on the confirmed pipeline's own `p_drc · τ_test · positivity` averaged over the delay distribution, with a logit-scale offset and a slow walk over onset date.
  Not yet validated.
  The ascertainment walk and the reproduction-number walk share the onset axis and are both least constrained late, so $R_t$ over the final fortnight and $C_T$ need reporting either side of this change.
- Added a symptom-onset nowcast and forecast (`forecast_onsets`), splitting the coming week's new onset reports into the part arising from onsets that have already happened but are not yet reported and the part from onsets that have not yet happened.
  The latent onset trajectory `cumulative_onsets` moved from `bvd_joint` to the shared `_latent` submodel so every composer carries it.
  The reported increment is scored across releases as the `onset reports` stream; the triangle's cumulative level is deliberately not scored, since every vintage rereads the whole figure and its ≈4% per-scan level error revises the total both ways.

- Added a results figure reading the triangle along the onset date: the latest digitised bar for each onset date against the posterior predictive for that bar and against the modelled onsets.
  The nowcast and forecast figure separates the latent components from the replicate the next vintage will print, since only the replicate is scored.

- De-boxed the anonymous `map(do)` closures on `bvd_joint`'s default log-density path (`confirmed_positivity_link = :composition`): extracted the composition-positivity loop to a plain `composition_positivity()` function and replaced three occupancy/split `map(1:n) do t …` blocks with elementwise broadcasts.
  Pure type-stability tidy-up; Mooncake gradient is bit-identical (same `hash(g)`).
  Clears the **layer-1 prerequisite** for the opt-in Enzyme reverse-mode backend — Enzyme cannot construct a shadow for anonymous closures that capture conditionally-scoped variables (they get boxed in `Base.RefValue`), and after this fix reaches LLVM's `nodecayed_phis!` pass (next blocker tracked in #445; #446).

### Fixes

- Restored the renamed clock-sensitivity chain reference (`chn_joint_fast_clock` → `chn_joint_exp_growth_clock`) in analysis diagnostics after a merge inadvertently reverted it to the old, undefined variable.
  This had broken the `Documenter → Render analysis` step on `main` when `BVD_RUN_SENSITIVITY=true` (#418).

### Documentation and infrastructure

- Added `data/README.md` documenting the two data sources, the direct-INSP fetch workflow via the WordPress REST API, the per-SitRep field checklist, and the drift-check protocol.
- Added Julia (`scripts/digitize_onset_curve.jl`) and Python (`scripts/digitize_onset_curve.py`) digitisation scripts for the symptom-onset epidemic curves, producing byte-identical CSVs.
  Python deps managed via `uv` (PEP 723).

### Dependencies

- Widened the Turing compat from `0.45` to `0.45, 0.46`, allowing the upstream package evolution while keeping 0.45 pinned as the working default (#415, #416).
- Updated compat bounds for ADTypes (1.22.2), CairoMakie (0.15.13), Distributions (0.25.129), LogDensityProblems (2.2.0), Integrals (4, 5.4), StatsFuns (2.2.0), SHA (0.7.0), Aqua (0.8.16), TestItemRunner (1.1.5), CensoredDistributions (0.2.22), and TestItems (1.0.0).

## v1.9.0

Changes since v1.8.0.

### Data

- Updated data including movement flows for those in isolation.

### Model

- Updated the molecular-clock time estimate to use the outbreak-specific BEAST X analysis (mbalaplacide2026, 139 BDBV genomes from 16 health zones, ~1.1E-3 subs/site/year).
  The genetic TMRCA baseline moves from 2026-03-25 (SD 15, fixed 1.2E-3 EBOV rate) to **2026-03-15** (SD 16, 95 HPD 09 Feb--12 Apr) under the Skygrid coalescent prior.
  Added a tree-prior sensitivity comparing the Exponential growth estimate (2026-03-08, SD 16, 95 HPD 01 Feb--05 Apr).
- Updated the growth-rate prior to the outbreak-specific doubling time from the same analysis: centre moves from 20 d (Cuomo-Dannenburg & Ghafari) to **11.7 d** (95 HPD 6.8--17.5, mbalaplacide2026), with the log-SD widened from 0.15 to 0.3 to match the wider credible interval.

### Report and forecasts

- Saved the one- to four-week-ahead forecasts as a release asset (`forecast.csv`), plus the one-week-back validation forecast (`forecast_validation.csv`), at each results release.
  Past forecasts were shown in the report but never stored, so they had to be reconstructed by re-running each past release's own code on that release's data; these are published separately as a backfill release.
  Each release now records the forecast it made, so it can later be scored against what is observed.
  This underpins the new cross-release forecast scoring (CRPS, log-scale CRPS, coverage, bias, and relative skill against a persistence baseline) shown on the sensitivity page.

### Documentation

- Updated all prose references to the genetic bound and growth-rate prior to cite the new virological.org report (v1045, mbalaplacide2026) and the outbreak-specific rate and doubling time.
- Added a tree-prior sensitivity section comparing the Skygrid and Exponential growth TMRCA estimates.

### Performance

- Halved the default post-warmup draws in `nuts_sample` from 2000 (2 chains x 1000) to 1000 total (2 chains x 500), and moved the docs fit registry (`build_fit_specs`, `fit_key`, `fit_content_hash`) to the same 500 x 2 setting.
  This roughly halves the sampling wall-clock at the cost of some effective sample size.
- Trimmed the default NUTS warmup cap in `nuts_sample` from `min(250, samples ÷ 2)` to `min(200, samples ÷ 2)`, so at the new `samples = 500` default each fit runs 200 adaptation steps rather than 250.
  Shortens warmup by a further ~20% per fit.

## v1.8.0

Changes since v1.7.0.

### Model

- Credited the repeat-control confirmation process in the confirmation sensitivity prior.
  Rule-out is investigative rather than a single negative PCR, so the effective sensitivity is higher than one assay draw (two controls give about 0.98).
  The headline `test_sensitivity_model` prior moves from the single-assay `Beta(10, 1.76)` (mean 0.85) to `Beta(38, 2)` (mean 0.95) on the confirmed and confirmed-deaths streams.
  The outbreak-size estimate is robust because the sensitivity enters the multiplicative ascertainment ridge (`p_drc · s_test · τ_test`); the ascertainment posterior re-centres (resolves the retesting/rule-out part of #374).
- Grounded the confirmed onset-to-sample delay on the NEJM DRC 2026 cohort (Akilimali et al.) as a standard part of the joint model.
  The onset-to-report and report-to-receipt legs already convolve to onset-to-sample for confirmed cases.
  The convolution's mean (the sum of the report and receipt leg means) and median (Wilson-Hilferty of the summed leg variances) are fitted to the reported 7.4 d and 4.8 d as soft Normal observations, with the reported 95% credible intervals as their SDs.
  This grounds the otherwise-unidentified laboratory-turnaround delay directly from the cohort's own uncertainty and adds no latent parameter.
  On by default in the joint fit; the single-stream and isolation fits lack the laboratory receipt leg and so do not carry it (resolves #359).

- Scored the confirmed-case laboratory positives as an overdispersed `BetaBinomial` of the observed analysed denominator instead of a plain `Binomial`.
  A plain `Binomial` on denominators of several hundred specimens gave posterior-predictive intervals far too tight, so the confirmed stream was systematically under-covered: the smooth pooled / composition-linked per-window positivity does not capture the day-to-day laboratory batching and within-window positivity heterogeneity the confirmed counts carry.
  A single intra-window overdispersion `ρ` (`confirmed_overdispersion_model`, weakly-informative `Beta(1, 24)`) inflates each window's variance to `n·p·(1 − p)·(1 + (n − 1)·ρ)`, identified across the laboratory windows, and recovers the `Binomial` as `ρ → 0`.
  The mean structure and the composition link that identifies the background `λ_bg` are unchanged.

### Documentation and infrastructure

- Excluded the published `released_estimates.csv` overlay from the fit content hash, so the render jobs reuse the matrix fits instead of refitting every model.
  The render step rewrites that overlay before rendering, which changed the data-tree digest and busted every fit cache key; the overlay feeds only the estimate-evolution figure and is not a fit input.
  `tree_sha256` and `content_hash` gained an exclude for non-input data files, and genuine data changes still refit.

## v1.7.0

Changes since v1.6.0.

### Data

- Added the situation-report `Tableau 6` treatment-centre patient-movement flows (CTE/CT/CI) as optional daily streams: admissions, in-care deaths, rule-outs and absconded patients (13–23 June).
  Each stream is resilient: an empty history is a no-op, so the model degrades to the occupancy backbone where a flow is not reported.
  Advanced the data through situation report 046 (29 June).

### Model

- Reworked the isolation submodel into a treatment-centre flow model that fits the Tableau 6 flows alongside occupancy.
  The bed length-of-stay is an outcome mixture, with the death and recovery branches weighted by an in-care case-fatality `CFR_iso = logistic(logit(CFR) + β_iso)` — a reported modifier on the infection case-fatality, identified by the in-care death flow rather than estimated independently.
  The daily discharge flows are scored as optional negative-binomial streams (resolves #338).
- Added a manual, opt-in occupancy reclassification-break offset.
  Break days are listed explicitly in `[occupancy_break_dates]`, replacing the removed threshold detector that flagged too many days.
  A level step is fitted into the modelled occupancy mean at each listed day, so the fit tracks a known between-report measurement-basis discontinuity without bending Rt to chase it.
  Each step is centred on zero, so the fit partitions it into reporting artifact vs real demand.
  The 19 June DHIS2 reclassification (occupancy 416 → 361, confirmed by the au-lit start-of-day stock) is listed; the joint fit with the isolation stream had been bending Rt up and down to chase this and the later missing-SitRep steps, which no single-stream fit shows.

### Report and forecasts

- Added one-week-ahead forecasts for the treatment-centre admissions, in-care deaths and rule-outs.
- Added a per-stream calibration plot (with the calibration table kept in a collapsible block), and posterior-predictive panels for the four flow streams.
  The treatment-centre flow methods section was rewritten, and the flow streams added to the data-overview table.
- Added a comparison of the confirmed-case projection against Chamla et al. as a second external comparator, forward-projected from a dedicated frozen fit at their 8 June confirmed-case calibration anchor.
  This carries the confirmed-case testing history, replacing the poorly-identified 27 May proxy that had effectively no testing data.
  The 8 June fit also shows as a vintage in the estimate-evolution overlay (resolves #340, #349).
- Refreshed the released-estimate evolution overlay to v1.6.0 and refresh it automatically in continuous integration before each documentation deploy.
  Dropped the per-release current-model re-fits from the estimate-evolution plot, keeping the matched-McCabe cut-offs and the one-week-back validation fit (resolves #341).
- Tightened the reproduction-number plot y-axis to 1.2 times the 90% upper bound so the credible band is legible (resolves #342).
- Added a posterior correlation heatmap across the key estimates (outbreak size, reproduction number, outbreak age, CFR, ascertainment, background, fraction tested and each stream's expected total) and a pairs plot of the per-stream modelled totals against each other and the observed value, so the size-versus-ascertainment trade-off and per-stream over/undershoot are visible in one place (resolves #346).

### Performance

- Halved the NUTS warmup: `nuts_sample` now defaults `n_adapts` to `min(250, samples ÷ 2)` (250 adaptation steps at the standard 1000 draws) instead of Turing's `min(1000, samples ÷ 2)` (500), cutting the discarded warmup iterations on every report fit.
  Pass `n_adapts` explicitly to override.
- Centred the per-stream pooled negative-binomial dispersion (`pooled_dispersion_model`) instead of drawing it non-centred, and made centred the default.
  The surveillance streams are data-rich, so the non-centred pooling funnelled as `τ → 0`; the centred form is an exact reparameterisation that removes the funnel (resolves #352).
- Put the bed-capacity baseline `C0` on the log scale (`LogNormal(log 450, 0.42)` in `bed_capacity_model` and `bed_capacity_walk_model`) instead of a truncated normal, so the whole capacity `C(t) = C0·exp(walk)` is log-consistent with no hard boundary, improving the worst-mixing capacity block (resolves #358).

### Fixes

- Relaxed the `tau_death` test assertion to non-negativity: the joint exposes the realised cut-off death-testing intensity (analysed over suspected, a diagnostic computed independently of the death volume), which is not a probability and can exceed one in a backlog regime.
- Widened the per-stream dispersion pooling-SD prior `τ` in `pooled_dispersion_model` from `HalfNormal(0.3)` to `HalfNormal(0.6)`, resolving a prior-data conflict where the posterior `τ` sat entirely above the old prior's tail because the stream dispersions genuinely span ~9× (resolves #336).
- Fixed the one-week-ahead forecast to project new counts over the horizon and add them to the cut-off cumulative, instead of scaling the cumulative stock by `exp(r·horizon)`, which made a below-one reproduction number imply an impossible shrinking cumulative in the Chamla comparison (`cases_cum`, `deaths_cum`, `confirmed_cum`, `confirmed_deaths_cum` and `recovered_cum`; resolves #351).

### Documentation and infrastructure

- Split the report into two literate pages rendered from a shared setup: an analysis page (methods, results, one-week-ahead forecast) and a sensitivity page (forecast validation, per-stream outbreak size, estimate evolution, McCabe and Chamla comparisons, delay and clock sensitivity), so the deploy no longer renders one 4.3k-line file in a single job (resolves #364).
- Fanned the documentation build into a `list → fit → render → combine` CI grid: one content-addressed, cached NUTS fit per matrix job, the two pages rendered in parallel from the cached chains, and a combine job that deploys and publishes, dropping the critical path from all fits serialised behind one runner to roughly the slowest single fit.
- Pinned the shared workspace-root `Manifest.toml` as the artifact the docs grid uploads and restores, since `docs/Project.toml` is a workspace member and resolves the root manifest rather than `docs/Manifest.toml`, so the `fit`, `render` and `combine` jobs resolve the same package set (resolves #368).
- Set `include-matrix: false` on the `render` job's env-cache step so the two render jobs restore the precompiled depot shared by `list` and `fit` instead of keying on the matrix `page`, which missed the shared cache and made each render re-precompile the whole stack (~530 deps) before rendering.

## v1.6.0

Changes since v1.5.0.

### Model

- The isolation BVD treatment length-of-stay uses the BDBV line-list admission-to-death delay as its prior.
- The reproduction-number random walk starts a month before the first situation report (`RT_WALK_LEAD = 28`, exposed as the `bvd_joint` keyword `rt_walk_lead`), so `R_t` can move over the weeks of transmission leading up to that report.
  The walk start is floored at the renewal start, and the `plot_rt` reconstruction uses the same knot grid.
- Added a supply-limited isolation/treatment-bed stream ("Patients en isolement"), the renewal analogue of the convolution secondary-observation model of EpiNow2.
  Bed occupancy may be supply-driven (demand can outstrip supply), so the model fits a latent bed demand, the suspect inflow carried through a length-of-stay survival (BVD cases with a sampled treatment stay, non-BVD suspects leaving after a sampled rule-out stay), right-censored at an effective bed capacity `ρ·C(t)` (a censored negative binomial).
  The capacity `C(t)` is a random walk (`bed_capacity_walk_model`) that tracks the beds being added and can be projected forward, pinned by the implied bed count (reported occupancy / "Taux d'occupation" rate) on the days a rate is published.
  The stream exposes the bed demand, occupancy, capacity, shortfall and utilisation, and carries its own observation dispersion.
  Added `convolve_survival`, the `treatment_admission_model` observation submodel, the `isolation_admission_model`, `bed_capacity_model` and `bed_capacity_walk_model` priors and the `treatment_only_model` single-stream composer (resolves #265).
  This is a single national model, so it cannot represent local bed saturation (Ituri at 93.9% occupancy on 13 June against Sud-Kivu 21.9%); the national shortfall understates the local unmet need.
- Gave the non-BVD isolation rule-out stay its own sampled length-of-stay (`ruleout_los`) in `treatment_admission_model`, separate from the report-to-receipt laboratory delay, so the occupancy identifies the rule-out stay on its own clock and the lab-turnaround delay is set by the testing, composition and confirmed-death streams.
  Exposes `isolation_ruleout_los_mean`.
- Added a recovered-among-confirmed stream ("cumul guéris"), the secondary-observation incidence analogue: survivors among the modelled daily confirmed cases, scaled by a recovery proportion and convolved with a confirmation-to-recovery delay, with its own observation dispersion.
  The recovery proportion is grounded on the case-fatality ratio (a recovered case is one that did not die) with a log-odds adjustment for the confirmed population, rather than estimated independently.
  The confirmed model exposes one daily confirmed-case series (`confirmed_daily`) that both the recovered stream and the cumulative- confirmed trajectory reuse.
  Added the `recovered_model` submodel and the `recovery_probability_model` prior.
- Added the `exports_joint_only_model` composer, which fits the Uganda export cases and deaths together over the one travel-gated at-risk prevalence.
  The single-stream comparison in the walkthrough now shows one joint "exports" fit instead of separate export-case and export-death fits.
- The one-week-ahead forecast also projects the isolation/treatment beds: the bed demand a week ahead (need under unconstrained supply) and the supply-limited occupancy it produces, whose gap is the projected bed shortfall, and the cumulative recovered total, each replicated with its own dispersion.
  Added `plot_forecast_beds`, which shows the projected bed need against the supply-limited occupancy and the shortfall in the walkthrough's forecast section.
- The forecast-versus-frozen validation now also scores the isolation beds: the frozen one-week-back fit conditions on the isolation occupancy, and the projected bed occupancy is compared against the beds actually held a week later (`forecast_vs_truth` gains an `isolation` argument, and `plot_forecast_beds_vs_truth` plots the projected occupancy against the observed beds).
  The bed check is weak at a one-week-back freeze because the reported occupancy rate starts only on 9 June, so the capacity rides its random walk back to the freeze date.
- Replaced the per-vintage step background random effect with a smooth daily lognormal random walk (`background_walk_model`): a per-day background with no reporting-vintage steps, gated to begin a report-to-receipt lead before the first suspected-case report, shared across the suspected-case and suspected-death streams, with a half-normal baseline and a tight random-walk innovation SD.
  This also removes the per-vintage step in the modelled cumulative-death trajectory.
- Widened the non-BVD background level prior so the laboratory positivity (210/755 ≈ 0.28 positive) identifies it.
  The suspect pool is inferred to be a minority BVD, which lowers the cumulative-infection estimate (`C_T`) with a wider credible interval.
- Gated the laboratory analysed-specimen capacity to the testing onset, so no specimens are modelled as analysed before testing existed.
- Redesigned the death pathway.
  Suspected deaths carry a death ascertainment `p_death` (the death analogue of the case ascertainment, with an informative prior centred high) and a non-BVD death background that applies a background CFR (`cfr_bg`) to the suspected-case background and lags it by the onset-to-death delay, so a background death follows its background case.
  The death background tracks the identified case background rather than a second free, outbreak-size- degenerate rate, and inherits the case background's smooth gated daily shape, so the modelled cumulative-death trajectory is smooth.
  Added the `death_ascertainment_model` and `background_cfr_model` priors.
- Rebuilt the confirmed-death stream as a laboratory pipeline mirroring the confirmed cases.
  The death analysed volume scales the modelled case analysed volume at the per-day suspected death-to-case ratio, times a testing-intensity scaling (`LogNormal(0, 0.25)`, centred on one), so death testing follows the laboratory's realised throughput; the death-to-case ratio carries the suspect-pool severity and the suspected-death level.
  The volume is scored through a death-pool composition positivity `p = s·q_death + (1−spec)(1−q_death)`, with `q_death` the BVD share of the suspected deaths from the death series' own components.
  The case volume carries the laboratory capacity onset, so the death volume inherits it and no deaths are confirmed before testing began.
  The joint exposes the `death_ascertainment`, `background_cfr`, `death_testing_scaling`, `tau_death` and `death_composition` deterministics and drops `m_death`.

### Data

- Added the daily "Patients en isolement" occupancy for 1-11 June (SitReps 018-028) as a structured `patients_isolated` column and the `[isolation_history]` manifest block.
  The fitted series begins 1 June where the all-patients column definition is stable; the narrower suspects-only count in SitReps 016-017 is a different quantity and is excluded.
  Corrected the SitRep 020 note (the PDF headline occupancy is 233, not the 173 the note claimed).
- Added the implied bed-capacity series (occupancy / reported "Taux d'occupation" rate ≈ 400-452 beds, 9-13 June) as the `[bed_capacity_history]` manifest block, which pins the bed capacity in the supply-limited isolation model.
- Added the cumulative "cumul guéris" recovered-among-confirmed total for 6-11 June (SitReps 023-028) as a structured `cumul_recovered` column and the `[recovered_history]` manifest block.
- Added the peer-reviewed McCabe et al. Lancet Infectious Diseases publication (online first 9 June 2026, DOI 10.1016/S1473-3099(26)00299-9) as a third scenario vintage in `REPORT_SCENARIOS_CI`, with inputs as of 27 May 2026 (1031 DRC cases, 240 deaths, three Uganda imports).
  Both methods now vary the epidemic doubling time (7/10/14 d); the back-calculation assumes 30% of deaths are attributable to Ebola.
  The published paper swaps the method numbers relative to the Imperial reports, which the noted convention reconciles.
  Recorded the matching frozen-data snapshot in `data/report-snapshot-27may.toml`.

### Analysis

- The walkthrough adds posterior-predictive panels for the isolation occupancy and recovered streams, a single-stream "in isolation" fit for the isolation occupancy, and surfaces the isolation length-of-stay and confirmation-to-recovery delays in the observation-delay table and pair plot, and the admission proportion, recovery probability and the two new per-stream dispersions in the surveillance-parameter table.
- Cite EpiNow2 [epinow2](@cite) for the convolution-and-scaling secondary-observation analogy, and fix the `epinow2` bibliography entry so the documentation build no longer warns about a missing field.
- The McCabe et al. scenario comparison now carries a third vintage, the 27 May 2026 Lancet publication, plotted beside our renewal estimate on 27 May, with a frozen re-fit at the 27 May cut-off added to the frozen-fit outbreak-size table.
- Quantified the per-vintage posterior-predictive checks with a per-stream calibration table (`stream_calibration`): the mean forecast bias and the empirical 50%/90% interval coverage of each stream's one-step-ahead conditional predictive, so the streams the joint fit reproduces less well can be read off rather than eyeballed.
  Added the `bias_sample` scoring helper (resolves #269).

### Documentation

- Added a one-page [Summary dashboard](@ref) for readers with limited time: the headline estimates as prose and tables alongside the reproduction number, infections-over-time and modelled-versus-observed reported-case figures.
  It reuses the artifacts written by the analysis build rather than re-fitting, so it refreshes whenever the data updates.

### Outputs

- Added the latent symptom onsets (the "symptomatic cases" outcome) to the shared posterior outputs.
  `posterior_draws.csv` gains a `cumulative_onsets_T` column, the cumulative symptom onsets by the cut-off per draw (the onset analogue of `C_T`), and a new `onsets_over_time.csv` records the daily new and cumulative onset trajectory over time with 30/60/90% credible intervals.
  Exposed through `onsets_over_time`.

## v1.5.0

Changes since v1.4.0.

### Model

- Confirmed deaths now carry the report-to-receipt laboratory delay, so the laboratory-confirmed-death series lags the death event rather than tracking it instantaneously and the confirmed case and death streams pay a consistent laboratory delay.
- Added an optional daily new-suspect inflow stream ("nouveaux cas suspects du jour") to the suspected-case likelihood.
  The post-26 May per-day counts are scored against the modelled daily suspected series at each report day, continuing the suspected signal where the frozen cumulative series stops, on days disjoint from it (#222).
- Added the deaths analogue, an optional daily new suspected-death inflow stream ("cas suspects du jour N (M deces)") to the suspected-death likelihood.
  The post-26 May per-day counts are scored against the modelled daily suspected-death series at each report day, continuing the suspected-death signal where the frozen cumulative series stops, on days disjoint from it, and a matching "New suspected deaths/day" posterior-predictive panel is added alongside the new-suspects-per-day panel.
- Collapsed the laboratory pipeline onto a single suspected-to-analysed volume, fit to the specimens-analysed series through one report-to-analysed delay.
  The received stream is still recorded but no longer fitted, and the post-cut-off 24-hour analysed volume is now fit directly.
- Late reporting windows, where the cumulative national analysed denominator stops, are scored in one submodel.
  A day with a published 24-hour analysed count anchors its positivity as a binomial on that count, and the remaining days are scored against the modelled laboratory volume.
  These are a reporting-format change rather than data blackouts, so the earlier "dark window" framing is dropped.
- Added the delay-corrected confirmed case-fatality ratio, the Nishiura et al. (2009) real-time correction computed per posterior draw on the modelled confirmed trajectory and sampled confirmation-to-death delay.
  The denominator shrinks from all confirmed cases to those expected to have had a fatal outcome resolve by the cut-off, debiasing the naive confirmed ratio.

### Forecast

- The one-week-ahead forecast and its validation now target the laboratory-confirmed case and confirmed death streams.
  The suspected reported cases and deaths are no longer published, so they no longer serve as forecast targets or as the last-week-versus-now comparison.

### Report

- Added a confirmed case-fatality ratio section, setting the delay-corrected confirmed CFR against the structural infection-based CFR and the naive confirmed ratio, with a comparison table and posterior-density plot.
- The estimate-evolution figure now draws each release as a discrete per-fit estimate with nested 30/60/90% intervals, read from `data/released_estimates.csv` rather than a hand-maintained literal.
  Frozen renewal re-fits are restricted to the integral-era release cut-offs, since renewal-era releases already are renewal fits.
  A new `scripts/refresh_releases.jl` pulls the per-release estimates from the tagged results releases.

### Data

- Captured the daily new-suspect counts (SitReps 021-024, 4-7 June) as a structured `new_daily_suspects` column in the scanned situation-report CSV and a `suspected_daily_history` block in the observation manifest.
- Captured the daily new suspected-death counts ("cas suspects du jour N (M deces)", SitReps 024-032, 7-15 June) as a structured `new_daily_suspected_deaths` column in the scanned situation-report CSV and a `suspected_daily_deaths_history` block in the observation manifest, the deaths analogue of the daily new-suspect inflow.
- Extended the confirmed case and death series to SitRep 025 (8 June).
- Added the trusted-day 24-hour analysed laboratory counts (1, 4-7 June) as a `tests_analysed_daily_history` block to anchor late-window positivity.

## v1.4.0

The methods switch flagged in v1.3.0: the continuous-time, fixed-growth-rate model is replaced by a discrete-time renewal model that is simpler and avoids the single-stream-versus-joint size tension of issue #212.
This is a substantial revision; the changes below are relative to v1.3.0.

### Model

- Replaced the integral exponential-growth model with a discrete-time renewal process on a daily grid.
  Infections follow the renewal equation under a time-varying reproduction number (a weekly log-scale random walk with an intervention ramp), and every observed stream sits downstream of latent onsets through its own sampled, discretised delay.
- The prior is placed on the growth rate (the molecular-clock doubling time) and the first reproduction number is derived forward through Euler–Lotka.
  The generation interval is a Gamma with shape and scale taken from the cited source and its reported uncertainty.
- The onset-to-event delays are taken from a Bayesian reanalysis of the 2012 Isiro line list on their natural Gamma parameters, with one onset-to- admission delay serving both suspected-case reporting and export detection and onset-to-death the convolution of two atomic components.
- Two-phase seeding: a single import grows through an unobserved cryptic exponential phase to the renewal start, with the outbreak age bounded by the genetic time to the most recent common ancestor.
- Confirmed positivity is tied to the suspect-pool composition through an assay sensitivity and specificity, and exports are travel-gated from infection and scored on their dated detection days.
- The DRC streams are fitted on the incidence scale, as the between-vintage increments across successive situation reports (the first vintage being the cumulative count to that date).

### Report

The report was rebuilt around the renewal model; the analyses carried over from v1.3.0 (the one-week-ahead forecast and its validation, the no-onward-transmission counterfactual, the delay and clock-rate sensitivity analyses, and the McCabe et al. comparison) were re-implemented for the new model rather than added here.

- Restructured the methods in generative order (infections, epidemiological processes, observation models, the joint model) with the model maths given explicitly.
- Reworked the figures (reproduction number with credible ribbons and sampled trajectories, cumulative infections, onsets and deaths, outbreak size by data stream, and estimate evolution across releases).
- The McCabe et al. scenario comparison now carries their reported 95% confidence intervals.
- The one-week-ahead forecast and its last-week-versus-now validation now target the laboratory-confirmed cases and confirmed deaths.
  The suspected reported cases and deaths are no longer reported, so they are dropped as forecast targets.

### Data

- Advanced the cut-off to 7 June 2026 (SitRep 024).
  The laboratory-confirmed streams run to the cut-off while the suspected streams stay frozen at their 26 May values.

## v1.3.0

!!! warning "Final release of this model formulation"

    This is the last planned release of the continuous-time, fixed-growth-rate model.
    The laboratory and testing observation model has outgrown the available data, and the joint fit now implies a larger outbreak than any single data stream does on its own (issue #212).
    We are replacing this model with a discrete-time renewal model, which is simpler and avoids these problems, in a follow-up release that will note the methods switch.
    Treat the estimates here as provisional.

Changes since v1.2.0.

### Data

- Advanced the model cut-off to 28 May 2026 and switched the DRC streams to the INSP national cumulative totals read from the situation-report PDFs, rather than the per-zone CSVs whose zone sums drop cases not yet attributed to a zone.
  The suspected streams are frozen at their 26 May values, after which INSP stopped publishing a national suspected total; the confirmed and laboratory streams run to 28 May.
- Added per-sitrep-vintage confirmed cases, confirmed deaths and laboratory throughput (samples received and analysed) to `data/observations.toml`, alongside the suspected cases and deaths.
- Extended the observed series through 5 June 2026 to validate the forecast out of sample.

### Modelling

- The joint model now fits four DRC streams per sitrep vintage (suspected cases, suspected deaths, laboratory-confirmed cases and laboratory-confirmed deaths) by conditioning on the between-vintage increments, alongside the Uganda exports and export deaths.
  A single-vintage stream reduces to the cumulative likelihood.
- Confirmed cases are fitted through a laboratory-throughput queue: suspects enter a received backlog after a report-to-receipt delay, a capacity-limited drain sets the samples analysed, and the new positives in each window are a Binomial on the samples newly analysed.
  Windows with no published analysed count fall back to the queue's expected throughput, so no free per-window denominator is introduced.
- Test positivity is severity-first: early specimens skew toward severe presentations and relax toward the latent case composition as analysed volume accrues.
- Suspected cases and deaths are BVD onset-to-report convolutions plus additive non-BVD background rates; confirmed deaths share the case-lab PCR sensitivity and specificity.
- Split ascertainment into independent DRC and Uganda reporting fractions (DRC centre 0.75), and recentred the growth prior on the molecular-clock 20-day doubling time ([cuomodannenburg2026](@cite)).
- Exports and export deaths are timed from infection via an infection→detection delay convolution rather than a rectangular detection window, reducing to the McCabe et al. window as the delay collapses to a point mass.
- The headline estimand is cumulative infections (`2^m`), with the under-ascertainment multiplier anchored on the laboratory-confirmed cases.

### Outputs

- Posterior summary table, a laboratory-pipeline pair plot, and posterior-predictive panels for the confirmed-case and confirmed-death streams in the per-stream-versus-joint grid.
- Recast the forecast around the four trusted quantities (infections, true BVD deaths, confirmed cases, confirmed deaths) over a one-week-ahead and a counterfactual-year horizon, dropping the untrusted suspected and tests-analysed streams.
- Restored the forecast validation as a last-week-vs-now out-of-sample check: fit the joint through 28 May, forecast forward, and score the predicted confirmed cases and deaths against the observed counts.
- Added a conditional one-step-ahead predictive across the sitrep series, each vintage predicting only its new increment.

### Documentation

- Surfaced the delay priors as equations, clarified that the latent pool is the true-case count rather than the tested or confirmed count, and added limitations on the constant-growth assumption and on per-sitrep increments mixing incidence with backfill.

### Infrastructure

- Added streaming progress to `nuts_sample` via an optional callback (a dependency-free file stream or TensorBoard), and optional Enzyme reverse-mode AD alongside the default Mooncake backend.

## v1.2.0

### Modelling

- Improved the comparison to the McCabe et al. report by making sure that 95% credible intervals are being compared and reordering it.
- Added a custom chain rule for `SpecialFunctions.gamma_inc`.
  This allows us to differentiate through the analytical solution to the gamma convolution integral.

### Data

- Moved the cut-off to 23 May 2026 and switched the DRC source from the WHO AFRO joint sitrep to the situation reports of the Institut National de Santé Publique (INSP), transcribed by [INRB-UMIE/Ebola_DRC_2026](https://github.com/INRB-UMIE/Ebola_DRC_2026).
  The INSP series gives a per-zone, per-sitrep daily vintage trajectory (suspected and confirmed; this analysis uses suspected).
  Cumulative counts at 23 May: 905 suspected DRC cases, 220 suspected DRC deaths, across the 12 reporting health zones.
  The 18 May INSP vintage (516 cases, 131 deaths) matches the WHO joint sitrep 01 total exactly.
- Updated Uganda to three travel-related imports with one death, reflecting the third import announced on 23 May 2026 (woman from DRC who travelled Arua to Entebbe to Kampala; tested positive on follow-up).
  Two further Uganda-confirmed cases announced the same day (a driver and a healthcare worker) are domestic contacts of the first import and are excluded from `exported_cases` because the model treats Uganda as imports only.
- Added a `reported_case_history` block in `data/observations.toml` with eight INSP sitrep vintages (14 May to 23 May 2026), ready for the cumulative-trajectory likelihood once it merges.

### Infrastructure

- Moved the submodels out of the analysis file and into the supporting package.
  Instead we now print these in the analysis.
- Added additional package infrastructure including `Aqua.jl` and `Jet.jl`.
- Streamlined the package unit tests.

## v1.1.0

### Modelling

- Bound the seeding time `T` from below with a soft prior on the genetic time to the most recent common ancestor (TMRCA), following a suggestion from Neil Ferguson to combine the genetic signal with the other data streams as a seeding bound.
- Switched the export deaths to a daily (time-resolved binned) Poisson process: a continuous survival weight for the no-death stretch before the first dated death, then a per-day Poisson from that day to the cut-off.
- Bound `T` with export-death timing through that survival weight, and with case-export detection timing through a first-export-detection survival term on the Uganda admission date.
  Dates supplied in `data/observations.toml`.
- Death-convolution quadrature adapted to the sampled delay scale.
- Added a clock-rate sensitivity: refit the joint model under the faster 1.9e-3 early-epidemic TMRCA estimate and compare the impact on outbreak size, seeding time and growth rate against the 1.2e-3 baseline.
- Sped up the deaths-among-exports likelihood: precompute the onset-to-death CDF once and reuse it across bin edges (`ExportDeathDelay`), replacing the per-node nested quadrature.
- Removed hardcoded death and case constants that diverged from the observations in `data/observations.toml`.
- Added a forecast validation: fit the joint model to the original report's data, project it forward to the current cut-off, and compare the predicted cumulative and new counts per stream against the counts observed since, as a table and a 2×3 coverage plot.

### Data

- Updated to the McCabe et al. 20 May 2026 report, comparing both report versions.
- Sourced the genetic TMRCA seeding bound from the BEAST temporal-tree estimate in the 2026-05-21 [virological.org](https://virological.org/t/initial-genomes-from-may-2026-bundibugyo-virus-disease-outbreak-in-the-democratic-republic-of-the-congo-and-uganda/1032) update (mean 2026-03-25, 95% HPD 2026-02-20 to 2026-04-20, at the 1.2e-3 EBOV clock rate this analysis assumes).

### Infrastructure

- Dropped MCMCChains for FlexiChains and prepared for registry release.
- CI docs preview PR comments and version-bump automation.

### Docs

- Added a scope note to the README and analysis report framing the work as an external view built on our understanding of real-time infectious disease dynamics, and inviting feedback, reuse and adaptation.
- Surfaced results from the README and analysis landing page, added stable and dev docs badges.
- Plotting and labelling fixes: surveillance dispersion on the 1/√k scale, predictive histograms labelled as frequency, and coarser (four-weekly) start-date axis ticks so the labels stay readable.
- Reworked the headline summary to report the credible intervals as sentences rather than leading with a median, defined the prior-IQR shift, and explained the reported-case scaling in terms of the DRC reporting fraction with a link to the pair plot.
- Replaced the model-structure diagram with a parameter-to-observation table.
- Culled promotional register in the analysis report.

## v1.0.0

First release.
A joint Bayesian re-analysis of the McCabe et al. report that fits all data streams together in a single Turing model over the latent cumulative case count.

- Conditions on the exported cases and DRC deaths the report uses, plus reported DRC cases (with an ascertainment component) and deaths among exported cases.
- Adds a no-onward-transmission projected-deaths counterfactual, a one-week-ahead forecast of newly reported cases, deaths and exports, and an onset-to-death delay sensitivity analysis.
- Replaces the deaths-convolution and small-growth-rate exports closed-form approximations with their exact forms.
- Maths-first analysis page with code folded behind dropdowns and a diagram of the model build-up.
- Compares against a joint reimplementation of the report's approach and its original published estimates.
