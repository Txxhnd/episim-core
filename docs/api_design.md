# API design

The public API is small and concrete: two functions, the plain data types
they take and return, and one error type. Everything else in the crate is
private.

## Public items

| Item | Kind | Purpose |
|---|---|---|
| `simulate_sir` | function | Run an SIR simulation. |
| `simulate_seir` | function | Run an SEIR simulation. |
| `simulate_sis` | function | Run an SIS simulation. |
| `simulate_sirs` | function | Run an SIRS simulation; returns `SirState` observations. |
| `simulate_seirs` | function | Run an SEIRS simulation; returns `SeirState` observations. |
| `estimate_sir_step_error`, `estimate_seir_step_error`, `estimate_sis_step_error`, `estimate_sirs_step_error`, `estimate_seirs_step_error` | function | Estimate the error the timestep introduces, by comparing with a run at half the step. |
| `SirParameters`, `SeirParameters`, `SisParameters`, `SirsParameters`, `SeirsParameters` | struct | Rate parameters, per day. |
| `SirState`, `SeirState`, `SisState` | struct | Compartment values (`SirState` also for SIRS, `SeirState` also for SEIRS); used for the initial state and for each observation. |
| `SimulationSettings` | struct | Duration, step limit, optional transmission and vaccination schedules, and how the run is integrated: a fixed timestep (`new`), or adaptive steps with a recording interval and tolerances (`adaptive`). `Clone`, not `Copy`. |
| `TransmissionSchedule` | struct | Piecewise-constant multiplier on the transmission rate, attached with `SimulationSettings::with_transmission_schedule`; `multiplier_at(day)` gives the multiplier in force. |
| `VaccinationSchedule` | struct | Piecewise-constant vaccination rate per day, the fraction of susceptibles moved to the recovered compartment, attached with `SimulationSettings::with_vaccination_schedule`; `rate_at(day)` gives the rate in force. Not for SIS. |
| `SimulationResult<S>` | struct | Trajectory, metrics, and diagnostics. The diagnostics count accepted steps in `steps_executed` and steps rejected by error control in `rejected_steps`, which is always 0 for a fixed-step run. |
| `Observation<S>` | struct | A time in days, the cumulative infections since day zero, and the state at that time. |
| `EpidemicMetrics` | struct | Model-derived summary metrics. |
| `SirParameters::effective_reproduction_number`, `SeirParameters::effective_reproduction_number`, `SisParameters::effective_reproduction_number`, `SirsParameters::effective_reproduction_number`, `SeirsParameters::effective_reproduction_number` | method | Model-derived effective reproduction number `R0 * S / N` in a given state. |
| `SimulationDiagnostics` | struct | Step count, population drift, tolerated negative values. |
| `StepErrorEstimate` | struct | Estimated largest absolute and relative error of a run. |
| `SimulationError` | enum | Every failure the library can report. |

```rust,ignore
pub fn simulate_sir(
    parameters: SirParameters,
    initial_state: SirState,
    settings: SimulationSettings,
) -> Result<SimulationResult<SirState>, SimulationError>;

pub fn simulate_seir(
    parameters: SeirParameters,
    initial_state: SeirState,
    settings: SimulationSettings,
) -> Result<SimulationResult<SeirState>, SimulationError>;
```

## Conventions

- **Concrete functions, no public model trait.** Each model has its own
  function and types. The solver and driver they share are internal. A
  public extension trait is deferred until there is a real need for one.
- **Arguments by value.** Parameter, state, and settings types are small and
  `Copy`.
- **Units in names.** Rates end in `_per_day` and times in `_days`.
- **Plain data for parameters and states.** Their fields are public and are
  validated when a simulation starts.
- **Validated settings.** `SimulationSettings` has private fields.
  `SimulationSettings::new(duration_days, step_days)` rejects values that
  are not finite and positive, and sets the step limit to 1,000,000.
  `with_max_steps` changes the limit and rejects zero.
  `with_record_every` records only every N-th step and rejects zero.
  The getters `step_days()` and `record_every()` return an `Option`, which
  is `Some` for these fixed-step settings.
  `SimulationSettings::adaptive(duration_days, record_interval_days)` makes
  settings for the adaptive solver instead, with the same step limit;
  `with_tolerances(relative_tolerance, absolute_tolerance_fraction)` changes
  its tolerances from `1e-6` and `1e-15`. The second is a fraction of the
  initial population, so the names carry the units. For adaptive settings
  `step_days()` and `record_every()` are `None`, and
  `record_interval_days()`, `relative_tolerance()` and
  `absolute_tolerance_fraction()` are `Some`; for fixed-step settings it is
  the other way round. `with_record_every` rejects adaptive settings and
  `with_tolerances` rejects fixed-step ones.
- **No panics on bad input.** The simulation functions and the settings
  constructors return `Result`.
- **No hidden state.** There are no globals and no randomness; the same
  inputs give the same result in the same environment.
- **No silent correction.** The library does not clip, rescale, or otherwise
  repair a numerical state. It reports the problem.

## Errors

`SimulationError` implements `Debug`, `Display`, `Clone`, `PartialEq`, and
`std::error::Error`. Its variants fall into five groups.

| Group | Variants | When |
|---|---|---|
| Invalid configuration | `InvalidParameter { name }`, `InvalidDuration`, `InvalidTimeStep`, `InvalidMaximumSteps`, `InvalidRecordInterval`, `InvalidTolerance`, `InvalidSchedule`, `ScheduleChangeOffStepGrid { day }`, `TimeStepTooLarge { max_step_days }`, `VaccinationWithoutImmunity` | A rate, duration, timestep, step limit, recording interval, tolerance or transmission or vaccination schedule is outside its valid range, a step count is given to adaptive settings or tolerances to fixed-step ones, a vaccination schedule is given to SIS, a schedule change is not a whole number of steps, or the timestep is too large for stable integration (the model's fastest decay rate times the step is above 2; `max_step_days` is the largest step that would be accepted). `name` is the field name, for example `"gamma_per_day"`. |
| Invalid initial population | `InvalidInitialState { compartment }`, `InvalidPopulation` | A compartment is negative or not finite, or the total is zero or not finite. |
| Numerical instability | `NonFiniteIntermediate { stage }`, `NonFiniteNumericalState { compartment }`, `NegativeCompartment { compartment }`, `PopulationConservationViolation` | The integration produced a value the library will not accept. |
| Resource limits | `StepLimitExceeded`, `TimeStepTooSmall`, `AllocationFailure` | The run needs more steps than allowed, a step too small for `f64` time, or more memory than could be reserved. |
| Invalid metrics | `MetricOverflow` | A metric is not finite, for example `beta / gamma` with an extremely small `gamma`. That case is reported before integration starts. |

`NonFiniteNumericalState` is the error for a non-finite value in an accepted
state. The solver checks its own output first, so in the current version a
non-finite value is reported as `NonFiniteIntermediate`.

Handling an error by group:

```rust
use episim_core::{SimulationError, SimulationSettings, SirParameters, SirState, simulate_sir};

let parameters = SirParameters { beta_per_day: 0.3, gamma_per_day: 0.0, mu_per_day: 0.0 };
let initial_state = SirState { susceptible: 990.0, infected: 10.0, recovered: 0.0 };
let settings = SimulationSettings::new(160.0, 0.25).expect("valid settings");

match simulate_sir(parameters, initial_state, settings) {
    Ok(result) => println!("{} observations", result.trajectory.len()),
    Err(SimulationError::InvalidParameter { name }) => println!("fix parameter {name}"),
    Err(other) => println!("simulation failed: {other}"),
}
```

## Stability

The public API may still change before 1.0. Version 0.2 made
`SimulationSettings` `Clone` but not `Copy`, because it can hold a
transmission schedule. Version 0.3 makes `step_days()` and `record_every()`
return an `Option` and adds `rejected_steps` to `SimulationDiagnostics`,
for the adaptive solver.
Version 0.4 adds the field `mu_per_day` to `SirParameters`,
`SeirParameters`, `SirsParameters` and `SeirsParameters`, so code that builds
them must set it; `0.0` keeps the results of 0.3.
Version 0.4 also adds `SeasonalForcing`, attached with the fallible
`SimulationSettings::with_seasonal_forcing`, which accepts adaptive settings
only, and the error variant `SeasonalForcingNeedsAdaptiveStep`. Nothing
existing changes.
Version 0.4 also makes `Observation` `#[non_exhaustive]` and gives it the
field `cumulative_vaccinations`; `EpidemicMetrics` gains
`cumulative_vaccinations` too. Code that read observations is unaffected;
code that built them with a struct literal (in its own tests, for example)
must compare their fields one by one instead.
Grouped SIR and SEIR come with `ContactMatrix`, their parameter and state
types (which hold vectors, so they are `Clone` but not `Copy`, and the
functions take them by reference), `GroupedObservation`, `GroupMetrics`,
`GroupedSimulationResult`, and `simulate_grouped_*` and
`estimate_grouped_*_step_error`. Nothing existing changes.

Version 0.4 adds `DoseSchedule`, attached with the fallible
`SimulationSettings::with_dose_schedule` (adaptive settings only), the
errors `ConflictingVaccinationSchedules` and `DosesNeedAdaptiveStep`, and two
diagnostics fields, `vaccination_depletions` and
`first_vaccination_depletion_day`. The private derivative of every model
gains a doses argument; nothing public breaks.

Version 0.4 adds the vaccine models SIRV, SEIRV, SIRSV and SEIRSV: four
parameter types, `SirvState` and `SeirvState`, and a `simulate_*` and
`estimate_*_step_error` function for each. Nothing existing changes.
`SimulationError` is marked `#[non_exhaustive]`: it may gain variants, so
the compiler requires a wildcard arm when you match on it.
`EpidemicMetrics` is `#[non_exhaustive]` too: it may gain fields, so code
outside the crate reads its fields but cannot build one with a struct
literal. `SimulationDiagnostics` is `#[non_exhaustive]` from version 0.3,
for the same reason. Metrics that only some models define, such as
`herd_immunity_threshold`, `final_size_fraction` and `endemic_prevalence`,
are `Option<f64>`.

Not part of the API in this version: estimation of `Rt` from case data,
serialization, and user-defined models.
