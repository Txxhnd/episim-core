# episim-core

A small Rust library for deterministic epidemiological simulation. It
integrates the SIR, SEIR, SIS, SIRS and SEIRS compartmental models, and
SIRV, SEIRV, SIRSV and SEIRSV with a vaccinated compartment, with a
fixed-step classical fourth-order Runge-Kutta (RK4) solver, or with an
adaptive solver that chooses its own steps, optionally with schedules of
interventions that change transmission and vaccinate over time. It returns
the full trajectory, model-derived metrics, and numerical diagnostics.

It is a small, dependency-free library with checked numerics, for embedding
in Rust programs and for teaching. It is not a replacement for broader tools
such as EpiModel or `{epidemics}` in R, which add stochastic, network and
age-structured models.

- Pure Rust, no runtime dependencies, no `unsafe` code.
- The simulation functions and the settings constructors return a `Result`
  with a typed error; invalid input does not panic.
- Numerical problems the library detects are reported, never patched over:
  compartment values are not clipped, and population conservation is checked
  after every step. A fixed-step solver cannot detect every inaccurate
  result; see the limitations below.

`episim-core` is a simulation engine, not a forecasting product. Its output
describes what the stated model does under the stated assumptions. It is not
calibrated against, or an estimate of, any real-world outbreak.

## Quick start

Add the crate with Cargo:

```sh
cargo add episim-core
```

or in `Cargo.toml`:

```toml
[dependencies]
episim-core = "0.3"
```

```rust
use episim_core::{SimulationError, SimulationSettings, SirParameters, SirState, simulate_sir};

fn main() -> Result<(), SimulationError> {
    // Rates are per day; compartments are population counts.
    let parameters = SirParameters {
        beta_per_day: 0.3,
        gamma_per_day: 0.1,
        mu_per_day: 0.0,
    };
    let initial_state = SirState {
        susceptible: 990.0,
        infected: 10.0,
        recovered: 0.0,
    };
    // Simulate 160 days with a fixed step of a quarter day.
    let settings = SimulationSettings::new(160.0, 0.25)?;

    let result = simulate_sir(parameters, initial_state, settings)?;

    for observation in result.trajectory.iter().step_by(80) {
        let state = observation.state;
        println!(
            "day {:>3}: S = {:6.1}, I = {:6.1}, R = {:6.1}",
            observation.time_days, state.susceptible, state.infected, state.recovered
        );
    }
    println!(
        "peak of {:.1} infectious on day {}",
        result.metrics.peak_infectious, result.metrics.peak_infectious_time_days
    );
    Ok(())
}
```

SEIR works the same way through `simulate_seir`, `SeirParameters`, and
`SeirState`, and SIS through `simulate_sis`, `SisParameters`, and
`SisState`, and SIRS through `simulate_sirs`, `SirsParameters` (with the
rate `omega_per_day` at which immunity wanes), and `SirState`; SEIRS takes
`SeirsParameters` and `SeirState`. In SIS recovery gives no immunity and in
SIRS and SEIRS immunity wanes, so instead of a final size their metrics
report `endemic_prevalence`, the fraction infected once the infection
settles. Two runnable examples print a fuller summary:

```sh
cargo run --example basic_sir
cargo run --example basic_seir
```

### Interventions over time

A `TransmissionSchedule` multiplies the transmission rate from given days on,
for example to model a lockdown. Attach it to the settings:

```rust
use episim_core::{
    SimulationError, SimulationSettings, SirParameters, SirState, TransmissionSchedule,
    simulate_sir,
};

let parameters = SirParameters { beta_per_day: 0.3, gamma_per_day: 0.1, mu_per_day: 0.0 };
let initial_state = SirState { susceptible: 990.0, infected: 10.0, recovered: 0.0 };

// Contacts at 40% from day 20, back to normal from day 50.
let lockdown = TransmissionSchedule::new(&[(20.0, 0.4), (50.0, 1.0)])?;
let settings = SimulationSettings::new(400.0, 0.25)?.with_transmission_schedule(lockdown)?;
let result = simulate_sir(parameters, initial_state, settings)?;

// Fewer people are infected than the 93% without the lockdown.
assert!(result.metrics.cumulative_incidence_fraction < 0.85);
// The final size formula assumes a constant transmission rate.
assert_eq!(result.metrics.final_size_fraction, None);
# Ok::<(), SimulationError>(())
```

A `VaccinationSchedule` vaccinates a fraction of the susceptibles each day,
moving them to the recovered compartment, in SIR, SEIR, SIRS and SEIRS (SIS
has no immune compartment and returns an error):

```rust
use episim_core::{
    SimulationError, SimulationSettings, SirParameters, SirState, VaccinationSchedule,
    simulate_sir,
};

let parameters = SirParameters { beta_per_day: 0.3, gamma_per_day: 0.1, mu_per_day: 0.0 };
let initial_state = SirState { susceptible: 990.0, infected: 10.0, recovered: 0.0 };

// 2% of susceptibles vaccinated a day from day 10.
let campaign = VaccinationSchedule::new(&[(10.0, 0.02)])?;
let settings = SimulationSettings::new(400.0, 0.25)?.with_vaccination_schedule(campaign)?;
let result = simulate_sir(parameters, initial_state, settings)?;

// Fewer people are infected than the 93% without vaccination.
assert!(result.metrics.cumulative_incidence_fraction < 0.8);
# Ok::<(), SimulationError>(())
```

Change days must fall on the step grid (a whole number of steps), so that
every step sees a single transmission rate and vaccination rate; a
vaccination schedule may also start on day 0. `SimulationSettings` holds the
schedules, so it is `Clone` but not `Copy`; clone settings to reuse them.

### Letting the solver choose the step

`SimulationSettings::adaptive` takes a duration and a recording interval
instead of a timestep. The solver, an adaptive Dormand–Prince 5(4) method,
then takes steps as long as its error tolerances allow, and schedule changes
may fall on any day:

```rust
use episim_core::{
    SimulationError, SimulationSettings, SirParameters, SirState, TransmissionSchedule,
    simulate_sir,
};

let parameters = SirParameters { beta_per_day: 0.3, gamma_per_day: 0.1, mu_per_day: 0.0 };
let initial_state = SirState { susceptible: 990.0, infected: 10.0, recovered: 0.0 };

// 160 days, one observation a day, and a lockdown from day 20.3 to day 50.7.
let lockdown = TransmissionSchedule::new(&[(20.3, 0.4), (50.7, 1.0)])?;
let settings = SimulationSettings::adaptive(160.0, 1.0)?.with_transmission_schedule(lockdown)?;
let result = simulate_sir(parameters, initial_state, settings)?;

assert_eq!(result.trajectory.len(), 161);
// It took fewer steps than there are days.
assert!(result.diagnostics.steps_executed < 160);
# Ok::<(), SimulationError>(())
```

`with_tolerances(relative, absolute_fraction)` sets the tolerances: the
first is a fraction of each value, the second a fraction of the initial
population. The defaults are `1e-6` and `1e-15`. Fixed-step RK4 remains the
default solver.

Two more examples are meant for teaching. One prints a whole outbreak as
CSV, one row per day, to chart in a spreadsheet; the other prints a table of
how peak, timing and final size change with R0:

```sh
cargo run --example outbreak_curve > outbreak.csv
cargo run --example r0_sweep
```

### Births and deaths

SIR, SEIR, SIRS and SEIRS take `mu_per_day`, one per-capita rate for births
and deaths. Births enter the susceptible compartment and every compartment
loses `mu_per_day` times its size, so the population stays constant. Set it
to `0.0` for a closed population.

```rust
use episim_core::{SimulationError, SimulationSettings, SirParameters, SirState, simulate_sir};

let parameters = SirParameters {
    beta_per_day: 0.5,
    gamma_per_day: 0.1,
    // A life expectancy of 70 years.
    mu_per_day: 1.0 / (70.0 * 365.0),
};
let initial_state = SirState { susceptible: 990.0, infected: 10.0, recovered: 0.0 };
let settings = SimulationSettings::new(365.0, 0.25)?;

let result = simulate_sir(parameters, initial_state, settings)?;
// New susceptibles keep arriving, so the infection persists: the metrics
// report an endemic level and no final size.
assert!(result.metrics.endemic_prevalence.is_some());
assert!(result.metrics.final_size_fraction.is_none());
# Ok::<(), SimulationError>(())
```

`R0` then counts deaths: `beta / (gamma + mu)`, times `sigma / (sigma + mu)`
in SEIR and SEIRS. SIS has no `mu_per_day`; use `gamma + mu` as its recovery
rate. See
[Mathematical models](https://github.com/Txxhnd/episim-core/blob/master/docs/mathematical_models.md).

### Age groups

`simulate_grouped_sir` and `simulate_grouped_seir` split the population
into groups that mix through a `ContactMatrix`. Row `i` is the person at
risk, and the matrix is used as given. Grouped models need the adaptive
solver.

```rust
use episim_core::{
    ContactMatrix, GroupedSirParameters, GroupedSirState, SimulationError, SimulationSettings,
    simulate_grouped_sir,
};

let parameters = GroupedSirParameters {
    beta_per_day: 0.2,
    gamma_per_day: 0.1,
    // Children meet children at 2 and adults at 0.5; adults meet children at
    // 0.125 and adults at 1.
    contacts: ContactMatrix::from_rows(&[vec![2.0, 0.5], vec![0.125, 1.0]])?,
};
let initial = GroupedSirState {
    susceptible: vec![1_990.0, 8_000.0],
    infected: vec![10.0, 0.0],
    recovered: vec![0.0, 0.0],
};
let result = simulate_grouped_sir(&parameters, &initial, SimulationSettings::adaptive(365.0, 1.0)?)?;
println!("R0 = {:.2}", result.metrics.basic_reproduction_number);
for (group, metrics) in ["children", "adults"].iter().zip(&result.group_metrics) {
    println!("{group}: peak on day {}", metrics.peak_infectious_time_days);
}
# Ok::<(), SimulationError>(())
```

`cargo run --example age_groups` shows why the orientation matters.

### Doses per day

A `DoseSchedule` gives a number of doses a day to the susceptibles, rather
than a fraction of them. The campaign stops exactly when the susceptibles
run out, and stays stopped until the schedule's next change. Dose schedules
need the adaptive solver.

```rust
use episim_core::{
    DoseSchedule, SimulationError, SimulationSettings, SirParameters, SirState, simulate_sir,
};

let parameters = SirParameters { beta_per_day: 0.3, gamma_per_day: 0.1, mu_per_day: 0.0 };
let initial_state = SirState { susceptible: 990.0, infected: 10.0, recovered: 0.0 };
// 16.5 doses a day from day 0.
let settings = SimulationSettings::adaptive(160.0, 1.0)?
    .with_dose_schedule(DoseSchedule::new(&[(0.0, 16.5)])?)?;
let result = simulate_sir(parameters, initial_state, settings)?;
let day = result.diagnostics.first_vaccination_depletion_day.unwrap();
assert!((day - 39.17).abs() < 0.01); // the susceptibles ran out on day 39
# Ok::<(), SimulationError>(())
```

### Vaccine efficacy

SIRV, SEIRV, SIRSV and SEIRSV add a vaccinated compartment `V`. The
vaccine is leaky: `vaccine_efficacy` is the reduction in susceptibility,
and protection can wane at `vaccine_waning_per_day`.

```rust
use episim_core::{
    SimulationError, SimulationSettings, SirvParameters, SirvState, VaccinationSchedule,
    simulate_sirv,
};

// A vaccine that prevents 80% of infections, protection lasting a year on
// average, given to 1% of the susceptibles a day from day 10.
let parameters = SirvParameters {
    beta_per_day: 0.3,
    gamma_per_day: 0.1,
    mu_per_day: 0.0,
    vaccine_efficacy: 0.8,
    vaccine_waning_per_day: 1.0 / 365.0,
    birth_vaccination_coverage: 0.0,
};
let initial_state = SirvState { susceptible: 990.0, infected: 10.0, recovered: 0.0, vaccinated: 0.0 };
let settings = SimulationSettings::new(160.0, 0.25)?
    .with_vaccination_schedule(VaccinationSchedule::new(&[(10.0, 0.01)])?)?;
let result = simulate_sirv(parameters, initial_state, settings)?;
println!("vaccinated on day 160: {:.0}", result.trajectory.last().unwrap().state.vaccinated);
# Ok::<(), SimulationError>(())
```

With births and deaths, `birth_vaccination_coverage` vaccinates a fraction
of newborns; `metrics.vaccinated_reproduction_number` tells whether the
infection can still invade. The existing models keep moving vaccinated
people straight to the recovered compartment: a perfect, permanent vaccine.

### Seasonal forcing

A `SeasonalForcing` multiplies the transmission rate by
`1 + amplitude * cos(2 pi (t - peak_day) / period_days)`, the standard way
to model the yearly waves of an endemic infection. It needs the adaptive
solver.

```rust
use episim_core::{
    SeasonalForcing, SimulationError, SimulationSettings, SirsParameters, SirState, simulate_sirs,
};

let parameters = SirsParameters {
    beta_per_day: 0.5,
    gamma_per_day: 0.1,
    omega_per_day: 1.0 / 365.0,
    mu_per_day: 0.0,
};
let initial_state = SirState { susceptible: 990.0, infected: 10.0, recovered: 0.0 };
// Transmission 30% above average on day 15 of each year, 30% below in summer.
let winter = SeasonalForcing::new(0.3, 365.0, 15.0)?;
let settings = SimulationSettings::adaptive(10.0 * 365.0, 1.0)?.with_seasonal_forcing(winter)?;

let result = simulate_sirs(parameters, initial_state, settings)?;
// A forced model has no equilibrium, so there is no endemic prevalence.
assert!(result.metrics.endemic_prevalence.is_none());
# Ok::<(), SimulationError>(())
```

Strongly forced models whose susceptibles are replenished (by births or
waning immunity) can settle into multi-year or irregular cycles. Read the
pattern of the peaks rather than the date or size of a given peak after a
few cycles, and compare a run with one at a tighter tolerance; see
[Numerical methods](https://github.com/Txxhnd/episim-core/blob/master/docs/numerical_methods.md).

## What a simulation returns

`SimulationResult` has three public fields.

| Field | Contents |
|---|---|
| `trajectory` | One `Observation` (time in days, cumulative infections and cumulative vaccinations since day zero, and the model state) for day zero and for every recorded integration step: every step by default, or every N-th step with `SimulationSettings::with_record_every`. The last one is always the final state, exactly at the requested duration. |
| `metrics` | Basic reproduction number `R0 = beta / gamma` (with births and deaths, `mu` is counted too); peak infectious population and the day it is first reached; new infections since the start, `C(T)`, and that number per head of the initial population; vaccinations given since the start, `W(T)`. Metrics that only some models define are `Option`s: the herd-immunity threshold `1 - 1/R0` (not SIS), the final size, the fraction infected by the end of the epidemic (SIR and SEIR without a varying schedule), and `endemic_prevalence`, the fraction infected at the endemic equilibrium (SIS, SIRS and SEIRS). |
| `diagnostics` | Steps executed, the largest absolute and relative population drift, and how many recorded values were negative within roundoff tolerance. |

Peak metrics are read from the recorded observations, so their time
resolution is the recording interval, which is the timestep by default.

The effective reproduction number at any point of a run, `R0 * S / N`, comes
from the parameters:

```rust
use episim_core::{SimulationError, SimulationSettings, SirParameters, SirState, simulate_sir};

let parameters = SirParameters { beta_per_day: 0.3, gamma_per_day: 0.1, mu_per_day: 0.0 };
let initial_state = SirState { susceptible: 990.0, infected: 10.0, recovered: 0.0 };
let result = simulate_sir(parameters, initial_state, SimulationSettings::new(160.0, 0.25)?)?;

for observation in result.trajectory.iter().step_by(40) {
    let effective_r = parameters.effective_reproduction_number(&observation.state)?;
    println!("day {:>3}: effective R = {effective_r:.2}", observation.time_days);
}
# Ok::<(), SimulationError>(())
```

With a transmission schedule, multiply by
`schedule.multiplier_at(observation.time_days)` to get the effective R the
run applied from that time on.

All of these are properties of the model. They are not estimates from case
data: in particular, the model's effective R is not the `Rt` that
public-health agencies estimate from surveillance.

## Model assumptions

All models assume:

1. A population of constant size: no migration, and births equal to deaths
   at the rate `mu_per_day`, 0 by default.
2. Homogeneous mixing.
3. Parameters that stay constant for the whole simulation, except that a
   transmission schedule can change the transmission rate on given days and
   a seasonal forcing can vary it smoothly.
4. Permanent immunity after recovery in SIR and SEIR, immunity that wanes
   in SIRS and SEIRS, and none in SIS.
5. Transmission only from the infected compartment.
6. Deterministic dynamics, with fractional "expected" population counts.

Transmission is frequency-dependent: new infections occur at the rate
`beta * S * I / N`, where `N` is the total of the initial state and stays
fixed. In SEIR the exposed compartment is a latent, non-infectious stage; it
is not the clinical incubation period.

## Scope and limitations

The library contains the SIR, SEIR, SIS, SIRS and SEIRS models, the vaccine
models SIRV, SEIRV, SIRSV and SEIRSV, grouped SIR and SEIR with a contact
matrix, and two solvers. It has no command-line interface, serialization, stochastic or
agent-based models, ageing between groups, parameter fitting, or estimation
of `Rt` from case data. Grouped models have no per-group vaccination, no
births and deaths, and no fixed-step solver. Only the transmission rate can vary smoothly, by a seasonal
forcing, and only with the adaptive solver.
Interventions are modelled as step changes in the transmission rate, in a
per-capita vaccination rate, or in a number of doses per day (adaptive
solver only; doses go to susceptibles only). Vaccine efficacy below 100% is leaky only (a reduction in
susceptibility), in the vaccine models. Births and deaths
share one rate, so the population cannot grow or shrink, and there are no
deaths caused by the disease.

There are two solvers. `SimulationSettings::new` selects the default, RK4
with a fixed step and no error control. `SimulationSettings::adaptive`
selects a Dormand–Prince solver that controls an estimate of each step's
error; it still keeps every step within the stability limit below, and it
controls the error of each step, not of the whole run. The adaptive solver
is new in 0.3.0; its stability evidence is described in
[Numerical methods](https://github.com/Txxhnd/episim-core/blob/master/docs/numerical_methods.md).

With a fixed step, choose one that is
small compared with `1 / beta`, `1 / sigma`, `1 / gamma`, and `1 / omega`.
A run is rejected with `TimeStepTooLarge` if the model's fastest decay rate
times the step exceeds 2, because RK4 damps too weakly beyond that and can
turn decay into growth; the error reports the largest step that would be accepted. A run
also stops with an error if a value becomes non-finite, a compartment goes
materially negative, or the population drifts. Below that limit a coarse
step is still inaccurate, and a plain run does not tell you so. To find out
how much error the step introduces, ask for an estimate:

```rust
use episim_core::{
    SimulationError, SimulationSettings, SirParameters, SirState, estimate_sir_step_error,
};

let parameters = SirParameters {
    beta_per_day: 0.3,
    gamma_per_day: 0.1,
    mu_per_day: 0.0,
};
let initial_state = SirState {
    susceptible: 990.0,
    infected: 10.0,
    recovered: 0.0,
};
let settings = SimulationSettings::new(160.0, 0.25)?;

let estimate = estimate_sir_step_error(parameters, initial_state, settings)?;
// With a quarter-day step no compartment is off by more than 0.001 people.
assert!(estimate.max_absolute_error < 1e-3);
# Ok::<(), SimulationError>(())
```

Every model has an `estimate_*_step_error` function. The estimate reruns the
simulation with every step split in two and compares the two runs, so it
costs about three times as much as one run. With adaptive settings it
reruns with both tolerances divided by 32 instead. Either way it measures
the error of the numerical integration only, not how well the model matches
reality, and it is an estimate, not a bound.

Every recorded observation is kept in memory (40 bytes each for SIR, 48 for
SEIR). To use a small step without storing every step, record every N-th
one:

```rust
use episim_core::{SimulationError, SimulationSettings};

// 16,000 steps of 0.01 days, recorded once per simulated day.
let settings = SimulationSettings::new(160.0, 0.01)?.with_record_every(100)?;
assert_eq!(settings.record_every(), Some(100));
# Ok::<(), SimulationError>(())
```

Every step is still integrated and checked. A run is limited to 1,000,000
steps unless you raise the limit with `SimulationSettings::with_max_steps`.

## Using it from JavaScript

`bindings/wasm/` is a small, working example of calling the library from
WebAssembly with `wasm-bindgen`: one function, an options object in,
typed arrays out, and errors with stable codes. It is not a published
package; see its
[README](https://github.com/Txxhnd/episim-core/blob/master/bindings/wasm/README.md)
and "Reproducibility across platforms" in
[Numerical methods](https://github.com/Txxhnd/episim-core/blob/master/docs/numerical_methods.md).

## Documentation

- [Mathematical models](https://github.com/Txxhnd/episim-core/blob/master/docs/mathematical_models.md): equations, units,
  assumptions, and metric definitions.
- [Numerical methods](https://github.com/Txxhnd/episim-core/blob/master/docs/numerical_methods.md): the RK4 scheme, time
  handling, and the checks applied to every step.
- [Architecture](https://github.com/Txxhnd/episim-core/blob/master/docs/architecture.md): module layout, data flow, and the
  performance baseline.
- [API design](https://github.com/Txxhnd/episim-core/blob/master/docs/api_design.md): public types, conventions, and errors.
- [Changelog](https://github.com/Txxhnd/episim-core/blob/master/CHANGELOG.md): what changed in each release.
- [Design studies](https://github.com/Txxhnd/episim-core/tree/master/design): the measurements and decisions behind the
  waning-immunity models and transmission schedules, and a competitive
  review.

API reference: `cargo doc --no-deps --open`.

## Development

Requires Rust 1.85 or newer.

```sh
cargo fmt --all -- --check
cargo clippy --all-targets --all-features -- -D warnings
cargo test
RUSTDOCFLAGS="-D warnings" cargo doc --no-deps --all-features
cargo bench
```

CI runs the first four on every push, and the tests again on Rust 1.85. The
evidence behind the step-size limits is an ignored test that takes about
four minutes in release mode; a separate workflow runs it every Monday:

```sh
cargo test --release --test stability_evidence_tests -- --ignored --nocapture
```

## License

Licensed under the [MIT License](https://github.com/Txxhnd/episim-core/blob/master/LICENSE).
