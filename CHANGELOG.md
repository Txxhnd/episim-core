# Changelog

All notable changes to this project are recorded in this file. The format
follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the
project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.4.0] - 2026-11-16

Births and deaths, seasonal forcing, vaccine models, doses per day, and
grouped SIR and SEIR. Under Cargo's rules for 0.x versions this release may
change the public API; the two breaking changes are marked below. Seasonal
forcing, dose schedules and the grouped models need the adaptive solver.

### Added

- Births and deaths at one rate, `mu_per_day`, for SIR, SEIR, SIRS and
  SEIRS. Births enter the susceptible compartment and every compartment
  loses `mu_per_day` times its size, so the population stays constant.
  `R0` becomes `beta / (gamma + mu)`, times `sigma / (sigma + mu)` in SEIR
  and SEIRS. With `mu_per_day > 0`, SIR and SEIR report `endemic_prevalence`
  and no `final_size_fraction`, and the endemic prevalence of SIRS and SEIRS
  counts deaths as well as waning.
- Stability evidence for births and deaths: one more ignored test of
  250,000 draws. No run is flagged.
- Seasonal forcing of the transmission rate: `SeasonalForcing` (amplitude
  in `[0, 1]`, period, peak day) multiplies `beta` by
  `1 + amplitude * cos(2 pi (t - peak_day) / period_days)`, together with
  any transmission schedule. Attached with the fallible
  `SimulationSettings::with_seasonal_forcing`, for adaptive settings only;
  fixed-step settings return the new error
  `SimulationError::SeasonalForcingNeedsAdaptiveStep`. Invalid inputs
  return `InvalidParameter` with the field's name. The solver evaluates the
  forcing at each stage's time, and the stability limit takes the largest
  multiplier, `1 + amplitude`. Under forcing with an amplitude above 0,
  `final_size_fraction` and `endemic_prevalence` are `None`;
  `basic_reproduction_number` and `herd_immunity_threshold` keep their
  baseline (time-averaged) values. An amplitude of 0 gives exactly the
  unforced result. The docs describe sensitive, irregular regimes of
  strongly forced models.
- Stability evidence for seasonal forcing, adaptive only: one more ignored
  test of 250,000 draws for each of the five models. No run is flagged or fails; the largest
  difference from a run at rtol 1e-12 is 6.4e-5 N (SIS).
- `tests/snapshot_tests.rs`: an ignored test that prints a fixed set of runs
  as bit patterns, to prove that a change leaves results unchanged.
- Grouped SIR and SEIR: the population split into groups that mix through
  a `ContactMatrix` (row `i` the person at risk, used as given).
  `GroupedSirParameters`, `GroupedSeirParameters`, `GroupedSirState`,
  `GroupedSeirState` (one vector per compartment), `GroupedObservation`
  (per-group cumulative infections and vaccinations, and a total),
  `GroupMetrics`, `GroupedSimulationResult`, `simulate_grouped_sir`,
  `simulate_grouped_seir` and their `estimate_*_step_error`. Adaptive
  only: fixed-step settings return the new error
  `GroupedModelNeedsAdaptiveStep`. `R0 = beta * rho(C) / gamma`, or the new
  error `ReproductionNumberNotConverged { lower, upper }`. The final size is
  reported per group and in total, and is exactly 0 in a group the
  infection cannot reach. A transmission schedule, seasonal forcing and one
  vaccination schedule for all groups apply. New error
  `GroupCountMismatch`. Example `examples/age_groups.rs`. Stability
  evidence: two ignored tests in `src/grouped/evidence.rs`, 250,000
  draws each; no run is flagged or fails.
- `ContactMatrix` (part of the grouped models, which ship with it): a
  validated matrix of contacts between groups, row `i` the person at
  risk, used as given, with `spectral_radius()` found by power iteration
  on its strongly connected components and certified by Collatz–Wielandt
  bounds. When it does not converge it returns the new error
  `SpectralRadiusNotConverged { lower, upper }` with those bounds, never a
  last iterate. New errors `InvalidContactMatrix` and
  `FinalSizeNotConverged`.
- Vaccine models SIRV, SEIRV, SIRSV and SEIRSV, with a vaccinated
  compartment `V`: `SirvParameters`, `SeirvParameters`, `SirsvParameters`,
  `SeirsvParameters`, `SirvState`, `SeirvState`, and `simulate_*` and
  `estimate_*_step_error` for each. The vaccine is leaky
  (`vaccine_efficacy`, the reduction in susceptibility), its protection
  wanes at `vaccine_waning_per_day`, and births and deaths reach `V`. With
  an efficacy of 1 and no vaccine waning each equals the existing model
  with vaccination. `effective_reproduction_number` counts the vaccinated
  at their susceptibility; `endemic_prevalence` is the root of a quadratic
  for the waning models and for SIRV and SEIRV with births. The stability
  limit takes the waning model's formula with `omega + vaccine waning`.
- Vaccination at birth for the vaccine models: `birth_vaccination_coverage`
  (0 for none) sends that fraction of births to `V`; the doses count as
  vaccinations. A new metric, `vaccinated_reproduction_number`, gives
  `R0 (1 - e v*)` at the disease-free balance; with vaccine waning it shows
  how far the simple `p e > 1 - 1/R0` threshold overstates protection. The
  vaccine models are new in this release, so the field is not a break.
- Stability evidence for the vaccine models: two more ignored tests.
  No run is flagged. Two accepted fixed-step SEIR-V runs end in
  `NegativeCompartment`; every adaptive run completes, within 5.3e-6 N of
  a run at rtol 1e-12.
- Doses per day: `DoseSchedule` gives a number of doses a day to the
  susceptibles. The campaign stops exactly when they run out (found within
  the step) and stays stopped until the schedule's next change. Attached
  with `SimulationSettings::with_dose_schedule`, adaptive settings only
  (new error `DosesNeedAdaptiveStep`); not together with a vaccination
  schedule (new error `ConflictingVaccinationSchedules`). The diagnostics
  gain `vaccination_depletions` and `first_vaccination_depletion_day`. Every
  dose counts in the cumulative vaccinations. Stability evidence: one more
  ignored test of 250,000 draws for each of eight models; no run is
  flagged or fails, and a campaign runs out in 5,134 (SIRS) to 185,694
  (SEIR) of them.
- `bindings/wasm/`: a working WebAssembly integration example (not
  published, not part of the crate's package) that wraps `simulate_sir` for
  JavaScript, with an options object in, typed arrays out and errors with
  stable codes; CI builds it and runs its Node test.
- `docs/numerical_methods.md` states what is reproducible across
  platforms: fixed-step runs matched natively and in WebAssembly in the
  cases tested; adaptive runs differed by about 1e-14 relative. Neither is
  a guarantee for other platforms or runs.
- Vaccinations are counted: `Observation::cumulative_vaccinations` (doses
  given since day zero) and `EpidemicMetrics::cumulative_vaccinations` (the
  total by the end). They count administrations, not people. Only runs that
  vaccinate integrate the count; other runs are unchanged, bit for bit.

### Changed

- **Breaking:** `Observation` is `#[non_exhaustive]`, so it can no longer be
  built with a struct literal outside the crate; compare its fields instead.
  This also lets later counts be added without breaking anyone.
- The step-error estimate of a vaccinating run also compares the
  cumulative vaccinations of the two runs.
- **Breaking:** `SirParameters`, `SeirParameters`, `SirsParameters` and
  `SeirsParameters` have a new field, `mu_per_day`. Code that builds them
  must set it; `0.0` gives the results of 0.3.0.
- With `mu_per_day > 0` the stability limit counts `mu` in every outflow,
  and SIR and SEIR use the limits of SIRS and SEIRS. Runs with
  `mu_per_day` at 0 are unchanged.

## [0.3.0] - 2026-11-15

The first release on crates.io. Vaccination schedules and an opt-in
adaptive solver. Under Cargo's rules for 0.x versions this release may
change the public API; the two breaking changes are marked below.
Fixed-step runs without vaccination give the same results as 0.2.1.

### Added

- `VaccinationSchedule`, a piecewise-constant vaccination rate that moves a
  fraction of the susceptibles per day to the recovered compartment,
  attached with `SimulationSettings::with_vaccination_schedule`, for SIR,
  SEIR, SIRS and SEIRS. Works with transmission schedules and with the
  step-error estimates. `rate_at(day)` gives the rate in force.
- `SimulationError::VaccinationWithoutImmunity`, returned when SIS is run
  with a schedule that vaccinates.
- An adaptive solver, opt-in:
  `SimulationSettings::adaptive(duration_days, record_interval_days)` runs
  any model with a Dormand–Prince 5(4) method that chooses its own steps and
  records at the given interval. Every step is capped at the fixed-step
  stability limit, and schedule changes may fall on any day. Fixed-step RK4
  remains the default and is unchanged.
- `SimulationSettings::with_tolerances(relative_tolerance,
  absolute_tolerance_fraction)`, with defaults `1e-6` and `1e-15`; the second
  is a fraction of the initial population.
- `SimulationSettings::record_interval_days()`, `relative_tolerance()` and
  `absolute_tolerance_fraction()`.
- `SimulationError::InvalidTolerance`.
- Stability evidence for the adaptive solver: three ignored tests of 250,000
  draws each (no schedule, a transmission schedule, a vaccination schedule),
  run by the weekly workflow. No run fails a state check or is flagged.
- Benchmarks comparing the adaptive solver with RK4 at equal accuracy. It
  is not faster; see `docs/architecture.md`.

### Changed

- **Breaking:** `SimulationSettings::step_days()` and `record_every()`
  return `Option<f64>` and `Option<usize>`. They are `Some` for fixed-step
  settings.
- **Breaking:** `SimulationDiagnostics` has a new field, `rejected_steps`,
  always 0 for fixed-step runs, and is now `#[non_exhaustive]`. Code outside
  the crate can read its fields but can no longer build one with a struct
  literal, so later diagnostics will not be breaking changes.
  `steps_executed` counts accepted steps, as before.
- The `estimate_*_step_error` functions accept adaptive settings: they
  rerun with both tolerances divided by 32 and report the largest
  difference.
- `SimulationSettings::with_record_every` returns `InvalidRecordInterval`
  for adaptive settings.
- Under vaccination the stability limit adds 1.25 times the largest
  vaccination rate in force to the model's fastest rate, `final_size_fraction`
  is `None`, and
  the SIRS and SEIRS `endemic_prevalence` accounts for the vaccination rate
  in force at the end of the run. Runs without vaccination are unchanged.
- The messages of `InvalidSchedule` and `ScheduleChangeOffStepGrid` no
  longer say "transmission", since they also cover vaccination schedules.

## [0.2.2] - 2026-11-14

Prepared for crates.io, but not tagged or published: its change ships in
0.3.0. No change to the library; compatible with 0.2.1.

### Changed

- The README links to the repository, so its links work on docs.rs, and
  installs the crate from crates.io.

## [0.2.1] - 2026-11-14

A patch release, compatible with 0.2.0: four fixes and package metadata.
Tagged `v0.2.1`; not published to crates.io.

### Fixed

- `TransmissionSchedule::multiplier_at` agrees with the multiplier the run
  applies at a recorded time on a decimal step grid: a change on day 0.9 now
  counts at the recorded time `3 * 0.3 = 0.8999999999999999`, within the
  same four-ulp tolerance as the step-grid check (issue #4).
- A schedule's multiplier is found by binary search, so a schedule with a
  change at every step no longer costs a scan of all changes per step
  (40,000 changes: 2.4 s before, 27 ms after; issue #5).
- The SEIR stability limit computes the coupled rate on rates scaled by a
  power of two, so it no longer overflows or underflows when every rate is
  scaled by a very large or very small factor. Ordinary inputs give the same
  limit to the last bit (issue #6).
- `final_size_fraction` solves for the newly infected fraction directly,
  with a series for `exp(-x) - 1 + x` near the threshold, so tiny seeds near
  `R0 = 1` are no longer lost to rounding (issue #7).

### Added

- `repository` in the package metadata.

## [0.2.0] - 2026-11-14

Transmission schedules for every model, a stricter SIRS stability limit, and
fixes to three metrics and the step-error estimate. Under Cargo's rules for
0.x versions this release may change the public API; the one breaking change
is marked below. Tagged `v0.2.0`; not published to crates.io.

### Added

- `TransmissionSchedule`, a piecewise-constant multiplier on the
  transmission rate, attached with
  `SimulationSettings::with_transmission_schedule`, for interventions such
  as lockdowns. Works with every model and with the step-error estimates.
  The stability limit uses the largest transmission rate in force.
- `SimulationError::InvalidSchedule` and
  `SimulationError::ScheduleChangeOffStepGrid { day }`.
- A GitHub Actions workflow, "Stability evidence", that runs the release-mode
  stability evidence test every Monday and on demand.

### Changed

- **Breaking:** `SimulationSettings` is `Clone` but no longer `Copy`, because
  it can hold a transmission schedule. Clone settings to reuse them after a
  call.
- Under a transmission schedule that changes the multiplier,
  `final_size_fraction` is `None`, and `endemic_prevalence` uses the
  multiplier in force at the end of the run.
- The SIRS stability limit is `beta + gamma + omega`, as for SEIRS, instead
  of `max(beta + gamma, omega)`. The old limit accepted steps that ended a
  quarter of the population away from the exact solution when `omega` was
  close to `beta + gamma`, and 1,215 of the evidence's accepted runs failed
  with `NegativeCompartment`. Steps it accepted may now return
  `TimeStepTooLarge`; at typical rates the largest step barely changes
  (4.9 days instead of 5 at `beta = 0.3`, `gamma = 0.1`, `omega = 0.01`).

### Fixed

- The step-error estimates split every step the run actually takes, including
  a final step shortened to the duration. They used to halve the nominal
  step, so a run whose only step was shorter than the nominal one reported an
  error of 0 (issue #1).
- SEIRS `endemic_prevalence` is computed from rate ratios, so it no longer
  overflows to 0 or loses precision when every rate is scaled by a very large
  or very small factor (issue #2).
- `final_size_fraction` is solved in fractions of the population, so it no
  longer overflows for populations near `f64::MAX` (issue #3).

- `endemic_prevalence` is 0 for SIS, SIRS and SEIRS runs that start with
  nobody infected (for SEIRS, nobody exposed or infected). It used to report
  the endemic level, `1 - 1/R0` for SIS, although such a run never leaves
  the disease-free state.

## [0.1.0] - 2026-11-13

The first version. Tagged `v0.1.0`; not published to crates.io.

### Added

- `simulate_sir` and `simulate_seir`: deterministic SIR and SEIR models with
  frequency-dependent transmission, a closed population, and constant
  parameters.
- `simulate_sis` and `estimate_sis_step_error`: the SIS model, in which
  recovery gives no immunity. Its `EpidemicMetrics` report
  `endemic_prevalence` instead of a herd-immunity threshold and final size.
- `simulate_sirs` and `estimate_sirs_step_error`: SIR with immunity that
  wanes at rate `omega_per_day`, using `SirState`. It reports
  `endemic_prevalence` and a herd-immunity threshold, and no final size.
- `simulate_seirs` and `estimate_seirs_step_error`: SEIR with immunity that
  wanes, using `SeirState`, with the same metrics as SIRS.
- A fixed-step classical fourth-order Runge-Kutta solver shared by all
  models. The final step is shortened so a run ends exactly at the requested
  duration.
- `SimulationSettings` with a validated duration and timestep, and a step
  limit that defaults to 1,000,000 and can be changed with `with_max_steps`.
- `SimulationSettings::with_record_every`, to store only every N-th step of
  a run while still integrating and checking every step.
- `estimate_sir_step_error` and `estimate_seir_step_error`, which estimate
  the error the timestep introduces by comparing a run with the same run at
  half the step.
- Model-derived threshold quantities: `effective_reproduction_number` on
  `SirParameters` and `SeirParameters` (`R0 * S / N` in any state), and the
  `herd_immunity_threshold` and `final_size_fraction` metrics. Both are
  `Option<f64>`, because models with waning immunity will not report them.
  `EpidemicMetrics` is `#[non_exhaustive]`.
- `Observation::cumulative_infections`: new infections since day zero,
  integrated with the compartments as `dC/dt = beta * S * I / N`.
  `cumulative_infections_since_start` is its value at the final time.
- `SimulationResult` with the full trajectory, `EpidemicMetrics` (basic
  reproduction number, peak infectious population and its time, cumulative
  infections, cumulative incidence fraction), and `SimulationDiagnostics`
  (steps executed, population drift, tolerated negative values).
- `SimulationError`, a typed, non-exhaustive error for invalid parameters,
  invalid initial states, unusable settings, numerical failures, resource
  limits, and non-finite metrics.
- Input checks before integration: parameter ranges, a finite and positive
  initial population, a timestep small enough for stable integration (the
  model's fastest decay rate times the step at most 2), and a finite
  `beta / gamma`.
- Checks after every step: finite values, no materially negative
  compartment, and relative population drift of at most `1e-9`. Values are
  never clipped.
- Examples `basic_sir` and `basic_seir`; teaching examples `outbreak_curve`
  (one outbreak as CSV, one row per day) and `r0_sweep` (peak, timing and
  final size across R0 values); Criterion benchmarks; and
  documentation of the models, the numerical method, the architecture, and
  the API.
