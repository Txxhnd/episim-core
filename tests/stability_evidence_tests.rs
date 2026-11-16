//! Evidence for the timestep stability limit.
//!
//! Every `simulate_*` function rejects a run when the model's fastest decay
//! rate times the step exceeds 2. That limit was chosen from
//! measurement, not derived, so this file keeps the measurement runnable.
//! It draws random configurations, runs each one at a step of one day and
//! again at 1/64 day, and counts accepted runs whose coarse result is
//! qualitatively wrong.
//!
//! The SIS rows reuse the SIR draws, so adding them changed no other row. The
//! exact SIS solution is logistic: `I` moves monotonically towards its
//! equilibrium `I*` and never crosses it, and the cumulative infections never
//! fall. A run is flagged if it breaks either property, or if its incidence
//! or final infected fraction misses the fine run by more than 0.1.
//!
//! The SIRS and SEIRS rows also reuse the SIR and SEIR draws, and take
//! `omega` from a second generator. No compartment of either model is monotone everywhere, so a run is
//! flagged if, over some coarse step, a compartment or the cumulative
//! infections move against the exact flow from the same starting state,
//! where that flow is monotone over the step. The exact flow is a run of 64
//! substeps from that state. A run is also flagged if its incidence or any
//! final compartment, as a fraction of `N`, misses the fine run by more than
//! 0.1.
//!
//! The measurement is ignored by default because it needs a release build:
//! about four minutes for both tests together. `docs/numerical_methods.md`
//! quotes its result.
//! The workflow `.github/workflows/stability-evidence.yml` runs it every
//! Monday and on demand.
//!
//! ```sh
//! cargo test --release --test stability_evidence_tests -- --ignored --nocapture
//! ```
//!
//! A second ignored test, `stability_evidence_with_schedules`, repeats the
//! measurement for runs with a transmission schedule; see its comment.
//!
//! A third ignored test, `stability_evidence_with_vaccination`, does the same
//! for runs with a vaccination schedule, for every model but SIS, which
//! rejects vaccination; see its comment.
//!
//! A fourth ignored test, `stability_evidence_with_births_and_deaths`, does
//! the same for runs with a birth and death rate `mu`, for every model but
//! SIS, which has none; see `gather_with_births_and_deaths`.
//!
//! Three more ignored tests, `adaptive_evidence`,
//! `adaptive_evidence_with_schedules` and `adaptive_evidence_with_vaccination`,
//! keep the evidence for the adaptive solver: the same configurations, run
//! adaptively at the default tolerances with one record a day, against RK4 at
//! 1/64 day. Their schedule changes are moved half a day later, so that the
//! solver must stop between two records; see `gather_adaptive`.
//!
//! An eighth ignored test, `adaptive_evidence_with_seasonal_forcing`, keeps
//! the evidence for seasonal forcing, which only the adaptive solver
//! supports: `gather`'s draws with a random forcing, run adaptively at the
//! default tolerances and compared with the same run at rtol 1e-12; see
//! `gather_forced`.
//!
//! Two more ignored tests, `stability_evidence_with_vaccine_models` and
//! `adaptive_evidence_with_vaccine_models`, keep the evidence for SIRV,
//! SEIRV, SIRSV and SEIRSV: the vaccination draws with a random efficacy,
//! vaccine waning and initial vaccinated share, fixed-step with and without
//! births and deaths, and adaptive with and without seasonal forcing; see
//! `gather_vaccine_models`.
//!
//! Two more, `stability_evidence_with_doses` and `adaptive_evidence_with_doses`,
//! keep the evidence for dose campaigns, which stop exactly when the
//! susceptibles run out; see `gather_doses`.
//!
//! A smaller sample is not kept in the normal suite: with 500 configurations
//! it could not detect either a loosened limit or a missing coupled SEIR rate,
//! while this one detects both.

use episim_core::{
    DoseSchedule, Observation, SeasonalForcing, SeirParameters, SeirState, SeirsParameters,
    SeirsvParameters, SeirvParameters, SeirvState, SimulationError, SimulationResult,
    SimulationSettings, SirParameters, SirState, SirsParameters, SirsvParameters, SirvParameters,
    SirvState, SisParameters, SisState, TransmissionSchedule, VaccinationSchedule, simulate_seir,
    simulate_seirs, simulate_seirsv, simulate_seirv, simulate_sir, simulate_sirs, simulate_sirsv,
    simulate_sirv, simulate_sis,
};

const POPULATION: f64 = 1000.0;
/// Changes smaller than this are rounding, not a wrong direction.
const TOLERANCE: f64 = 1e-9 * POPULATION;
/// Largest accepted difference in the cumulative incidence fraction.
const MAX_INCIDENCE_ERROR: f64 = 0.1;

/// A small deterministic generator, so the evidence is reproducible without
/// adding a dependency.
struct Generator(u64);

impl Generator {
    /// Next value in `[0, 1)`.
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

#[derive(Debug, Default)]
struct Evidence {
    accepted_sir: u32,
    accepted_seir: u32,
    accepted_sis: u32,
    accepted_sirs: u32,
    accepted_seirs: u32,
    /// One line per accepted run that is qualitatively wrong.
    flagged: Vec<String>,
}

/// Whether some entry moved from `before` to `after` against the exact flow
/// from `before`, over a step on which that flow is monotone.
fn against_exact_flow<const N: usize>(
    before: [f64; N],
    after: [f64; N],
    exact: &[[f64; N]],
) -> bool {
    (0..N).any(|entry| {
        let rising = exact.windows(2).all(|pair| pair[1][entry] > pair[0][entry]);
        let falling = exact.windows(2).all(|pair| pair[1][entry] < pair[0][entry]);
        let change = after[entry] - before[entry];
        (rising && change < -TOLERANCE) || (falling && change > TOLERANCE)
    })
}

/// SIR compartments and cumulative infections of an observation.
fn sir_entries(observation: &Observation<SirState>) -> [f64; 4] {
    let state = observation.state;
    [
        state.susceptible,
        state.infected,
        state.recovered,
        observation.cumulative_infections,
    ]
}

/// SEIR compartments and cumulative infections of an observation.
fn seir_entries(observation: &Observation<SeirState>) -> [f64; 5] {
    let state = observation.state;
    [
        state.susceptible,
        state.exposed,
        state.infected,
        state.recovered,
        observation.cumulative_infections,
    ]
}

/// Runs `configurations` random cases of each model and collects the evidence.
fn gather(configurations: u32) -> Evidence {
    let mut generator = Generator(42);
    // A second generator, so that adding waning immunity changed no other draw.
    let mut omega_generator = Generator(7);
    let mut evidence = Evidence::default();
    for _ in 0..configurations {
        // Rates up to 2.1 per day with a one-day step reach well past the
        // limit, so both the accepting and the rejecting side are exercised.
        let beta = generator.unit() * 2.1;
        let sigma = (generator.unit() * 2.1).max(1e-3);
        let gamma = (generator.unit() * 2.1).max(1e-3);
        let mut duration = 2.0 + (generator.unit() * 40.0).floor();
        // Some durations end with a shortened final step.
        if generator.unit() < 0.3 {
            duration += generator.unit();
        }
        let (a, b, c, d) = (
            generator.unit(),
            generator.unit(),
            generator.unit() * 0.2,
            generator.unit(),
        );
        let omega = (omega_generator.unit() * 2.1).max(1e-3);
        let coarse = SimulationSettings::new(duration, 1.0).unwrap();
        let fine = SimulationSettings::new(duration, 1.0 / 64.0).unwrap();

        let parameters = SirParameters {
            beta_per_day: beta,
            gamma_per_day: gamma,
            mu_per_day: 0.0,
        };
        let total = a + b + c;
        let initial = SirState {
            susceptible: POPULATION * a / total,
            infected: POPULATION * b / total,
            recovered: POPULATION * c / total,
        };
        if let (Ok(run), Ok(reference)) = (
            simulate_sir(parameters, initial, coarse.clone()),
            simulate_sir(parameters, initial, fine.clone()),
        ) {
            evidence.accepted_sir += 1;
            let wrong_direction = run.trajectory.windows(2).any(|pair| {
                let (before, after) = (pair[0].state, pair[1].state);
                after.recovered < before.recovered - TOLERANCE
                    || after.susceptible > before.susceptible + TOLERANCE
                    // Below the epidemic threshold the infected must decline.
                    || (beta * before.susceptible / POPULATION < gamma
                        && after.infected > before.infected + TOLERANCE)
            });
            let incidence_error = (run.metrics.cumulative_incidence_fraction
                - reference.metrics.cumulative_incidence_fraction)
                .abs();
            if wrong_direction || incidence_error > MAX_INCIDENCE_ERROR {
                evidence.flagged.push(format!(
                    "SIR {parameters:?} {initial:?} duration {duration}: \
                     wrong direction {wrong_direction}, incidence error {incidence_error}"
                ));
            }
        }

        let parameters = SeirParameters {
            beta_per_day: beta,
            sigma_per_day: sigma,
            gamma_per_day: gamma,
            mu_per_day: 0.0,
        };
        let total = a + b + c + d;
        let initial = SeirState {
            susceptible: POPULATION * a / total,
            exposed: POPULATION * d / total,
            infected: POPULATION * b / total,
            recovered: POPULATION * c / total,
        };
        if let (Ok(run), Ok(reference)) = (
            simulate_seir(parameters, initial, coarse.clone()),
            simulate_seir(parameters, initial, fine.clone()),
        ) {
            evidence.accepted_seir += 1;
            let wrong_direction = run.trajectory.windows(2).any(|pair| {
                let (before, after) = (pair[0].state, pair[1].state);
                after.recovered < before.recovered - TOLERANCE
                    || after.susceptible > before.susceptible + TOLERANCE
                    // Below the epidemic threshold the infected and exposed
                    // together must decline.
                    || (beta * before.susceptible / POPULATION < gamma
                        && after.exposed + after.infected
                            > before.exposed + before.infected + TOLERANCE)
            });
            let incidence_error = (run.metrics.cumulative_incidence_fraction
                - reference.metrics.cumulative_incidence_fraction)
                .abs();
            if wrong_direction || incidence_error > MAX_INCIDENCE_ERROR {
                evidence.flagged.push(format!(
                    "SEIR {parameters:?} {initial:?} duration {duration}: \
                     wrong direction {wrong_direction}, incidence error {incidence_error}"
                ));
            }
        }

        let parameters = SisParameters {
            beta_per_day: beta,
            gamma_per_day: gamma,
        };
        let initial = SisState {
            susceptible: POPULATION * a / (a + b),
            infected: POPULATION * b / (a + b),
        };
        if let (Ok(run), Ok(reference)) = (
            simulate_sis(parameters, initial, coarse.clone()),
            simulate_sis(parameters, initial, fine.clone()),
        ) {
            evidence.accepted_sis += 1;
            let equilibrium = run.metrics.endemic_prevalence.unwrap() * POPULATION;
            let wrong_direction = run.trajectory.windows(2).any(|pair| {
                let (before, after) = (pair[0].state.infected, pair[1].state.infected);
                // Away from the equilibrium, or across it.
                (after - equilibrium).abs() > (before - equilibrium).abs() + TOLERANCE
                    || ((before - equilibrium) * (after - equilibrium) < 0.0
                        && (after - equilibrium).abs() > TOLERANCE)
                    || pair[1].cumulative_infections < pair[0].cumulative_infections - TOLERANCE
            });
            let incidence_error = (run.metrics.cumulative_incidence_fraction
                - reference.metrics.cumulative_incidence_fraction)
                .abs();
            let final_error = (run.trajectory.last().unwrap().state.infected
                - reference.trajectory.last().unwrap().state.infected)
                .abs()
                / POPULATION;
            if wrong_direction
                || incidence_error > MAX_INCIDENCE_ERROR
                || final_error > MAX_INCIDENCE_ERROR
            {
                evidence.flagged.push(format!(
                    "SIS {parameters:?} {initial:?} duration {duration}: \
                     wrong direction {wrong_direction}, incidence error {incidence_error}, \
                     final error {final_error}"
                ));
            }
        }

        let parameters = SirsParameters {
            beta_per_day: beta,
            gamma_per_day: gamma,
            omega_per_day: omega,
            mu_per_day: 0.0,
        };
        let total = a + b + c;
        let initial = SirState {
            susceptible: POPULATION * a / total,
            infected: POPULATION * b / total,
            recovered: POPULATION * c / total,
        };
        if let (Ok(run), Ok(reference)) = (
            simulate_sirs(parameters, initial, coarse.clone()),
            simulate_sirs(parameters, initial, fine.clone()),
        ) {
            evidence.accepted_sirs += 1;
            let wrong_direction = run.trajectory.windows(2).any(|pair| {
                let step = pair[1].time_days - pair[0].time_days;
                let local = SimulationSettings::new(step, step / 64.0).unwrap();
                // A start with a tolerated negative value is not a valid state.
                let Ok(exact) = simulate_sirs(parameters, pair[0].state, local) else {
                    return false;
                };
                let exact: Vec<_> = exact.trajectory.iter().map(sir_entries).collect();
                against_exact_flow(sir_entries(&pair[0]), sir_entries(&pair[1]), &exact)
            });
            let (last, fine_last) = (
                sir_entries(run.trajectory.last().unwrap()),
                sir_entries(reference.trajectory.last().unwrap()),
            );
            // The last entry is the cumulative infections, so this covers the incidence.
            let final_error = (0..4)
                .map(|entry| (last[entry] - fine_last[entry]).abs() / POPULATION)
                .fold(0.0, f64::max);
            if wrong_direction || final_error > MAX_INCIDENCE_ERROR {
                evidence.flagged.push(format!(
                    "SIRS {parameters:?} {initial:?} duration {duration}: \
                     wrong direction {wrong_direction}, final error {final_error}"
                ));
            }
        }

        let parameters = SeirsParameters {
            beta_per_day: beta,
            sigma_per_day: sigma,
            gamma_per_day: gamma,
            omega_per_day: omega,
            mu_per_day: 0.0,
        };
        let total = a + b + c + d;
        let initial = SeirState {
            susceptible: POPULATION * a / total,
            exposed: POPULATION * d / total,
            infected: POPULATION * b / total,
            recovered: POPULATION * c / total,
        };
        if let (Ok(run), Ok(reference)) = (
            simulate_seirs(parameters, initial, coarse.clone()),
            simulate_seirs(parameters, initial, fine.clone()),
        ) {
            evidence.accepted_seirs += 1;
            let wrong_direction = run.trajectory.windows(2).any(|pair| {
                let step = pair[1].time_days - pair[0].time_days;
                let local = SimulationSettings::new(step, step / 64.0).unwrap();
                // A start with a tolerated negative value is not a valid state.
                let Ok(exact) = simulate_seirs(parameters, pair[0].state, local) else {
                    return false;
                };
                let exact: Vec<_> = exact.trajectory.iter().map(seir_entries).collect();
                against_exact_flow(seir_entries(&pair[0]), seir_entries(&pair[1]), &exact)
            });
            let (last, fine_last) = (
                seir_entries(run.trajectory.last().unwrap()),
                seir_entries(reference.trajectory.last().unwrap()),
            );
            // The last entry is the cumulative infections, so this covers the incidence.
            let final_error = (0..5)
                .map(|entry| (last[entry] - fine_last[entry]).abs() / POPULATION)
                .fold(0.0, f64::max);
            if wrong_direction || final_error > MAX_INCIDENCE_ERROR {
                evidence.flagged.push(format!(
                    "SEIRS {parameters:?} {initial:?} duration {duration}: \
                     wrong direction {wrong_direction}, final error {final_error}"
                ));
            }
        }
    }
    evidence
}

#[test]
#[ignore = "minutes in release mode; run with --release -- --ignored --nocapture"]
fn full_stability_evidence() {
    let evidence = gather(250_000);
    println!(
        "accepted SIR runs: {}, accepted SEIR runs: {}, accepted SIS runs: {}, \
         accepted SIRS runs: {}, accepted SEIRS runs: {}, flagged: {}",
        evidence.accepted_sir,
        evidence.accepted_seir,
        evidence.accepted_sis,
        evidence.accepted_sirs,
        evidence.accepted_seirs,
        evidence.flagged.len()
    );
    assert!(
        evidence.accepted_sir >= 200_000,
        "{}",
        evidence.accepted_sir
    );
    assert!(
        evidence.accepted_seir >= 80_000,
        "{}",
        evidence.accepted_seir
    );
    assert!(evidence.accepted_sis >= 80_000, "{}", evidence.accepted_sis);
    // The SIRS limit, beta + gamma + omega, accepts about one configuration
    // in seven at a one-day step.
    assert!(
        evidence.accepted_sirs >= 30_000,
        "{}",
        evidence.accepted_sirs
    );
    // The SEIRS limit is conservative; it accepts about one configuration in 29.
    assert!(
        evidence.accepted_seirs >= 6_000,
        "{}",
        evidence.accepted_seirs
    );
    assert!(evidence.flagged.is_empty(), "{:#?}", evidence.flagged);
}

/// Whether a scheduled run goes wrong: over some step, an entry moves against
/// the exact flow from the same state, or a final entry misses the fine run
/// by more than 0.1 N. Every step lies in one segment of each schedule, so the
/// exact flow over it is a constant-parameter run with the values in force at
/// the step's start, `local(state, start day, step)`, with 64 substeps.
fn scheduled_run_flagged<S: Copy, const K: usize>(
    run: &[Observation<S>],
    fine_last: &Observation<S>,
    entries: fn(&Observation<S>) -> [f64; K],
    local: impl Fn(S, f64, f64) -> Result<Vec<Observation<S>>, SimulationError>,
) -> bool {
    let wrong_direction = run.windows(2).any(|pair| {
        let step = pair[1].time_days - pair[0].time_days;
        // A start with a tolerated negative value is not a valid state.
        let Ok(exact) = local(pair[0].state, pair[0].time_days, step) else {
            return false;
        };
        let exact: Vec<_> = exact.iter().map(entries).collect();
        against_exact_flow(entries(&pair[0]), entries(&pair[1]), &exact)
    });
    let (last, reference) = (entries(run.last().unwrap()), entries(fine_last));
    // The last entry is the cumulative infections, so this covers the incidence.
    let final_error = (0..K)
        .map(|entry| (last[entry] - reference[entry]).abs() / POPULATION)
        .fold(0.0, f64::max);
    wrong_direction || final_error > MAX_INCIDENCE_ERROR
}

/// SIS compartments and cumulative infections of an observation.
fn sis_entries(observation: &Observation<SisState>) -> [f64; 3] {
    let state = observation.state;
    [
        state.susceptible,
        state.infected,
        observation.cumulative_infections,
    ]
}

/// Runs a model coarse and fine with `$schedule`, counts the run as accepted
/// when both succeed, and records it as flagged per `scheduled_run_flagged`.
/// `$scaled` builds the model's parameters with beta multiplied by its argument.
macro_rules! scheduled_row {
    ($evidence:expr, $index:expr, $label:expr, $simulate:ident, $initial:expr, $scaled:expr,
     $schedule:expr, $duration:expr, $entries:expr) => {{
        let with = |step: f64| {
            SimulationSettings::new($duration, step)
                .unwrap()
                .with_transmission_schedule($schedule.clone())
                .unwrap()
        };
        if let (Ok(run), Ok(reference)) = (
            $simulate($scaled(1.0), $initial, with(1.0)),
            $simulate($scaled(1.0), $initial, with(1.0 / 64.0)),
        ) {
            $evidence.accepted[$index] += 1;
            let local = |state, start: f64, step: f64| {
                $simulate(
                    $scaled($schedule.multiplier_at(start)),
                    state,
                    SimulationSettings::new(step, step / 64.0).unwrap(),
                )
                .map(|result| result.trajectory)
            };
            if scheduled_run_flagged(
                &run.trajectory,
                reference.trajectory.last().unwrap(),
                $entries,
                local,
            ) {
                $evidence.flagged.push(format!(
                    "{} {:?} {:?} duration {}",
                    $label,
                    $scaled(1.0),
                    $schedule,
                    $duration
                ));
            }
        }
    }};
}

#[derive(Debug, Default)]
struct ScheduledEvidence {
    /// Accepted runs of SIR, SEIR, SIS, SIRS and SEIRS, in that order.
    accepted: [u32; 5],
    flagged: Vec<String>,
}

/// As `gather`, for runs with a transmission schedule. The configurations
/// repeat `gather`'s draws (generators 42 and 7), and a third generator
/// (seed 11) adds a three-segment schedule: changes on whole days, so on the
/// one-day and 1/64-day grids, and multipliers in `[0, 2)`. The stability
/// limit must then hold for the largest beta in force.
fn gather_scheduled(configurations: u32) -> ScheduledEvidence {
    let mut generator = Generator(42);
    let mut omega_generator = Generator(7);
    let mut schedule_generator = Generator(11);
    let mut evidence = ScheduledEvidence::default();
    for _ in 0..configurations {
        let beta = generator.unit() * 2.1;
        let sigma = (generator.unit() * 2.1).max(1e-3);
        let gamma = (generator.unit() * 2.1).max(1e-3);
        let mut duration = 2.0 + (generator.unit() * 40.0).floor();
        if generator.unit() < 0.3 {
            duration += generator.unit();
        }
        let (a, b, c, d) = (
            generator.unit(),
            generator.unit(),
            generator.unit() * 0.2,
            generator.unit(),
        );
        let omega = (omega_generator.unit() * 2.1).max(1e-3);
        let first_change = 1.0 + (schedule_generator.unit() * (duration - 1.0)).floor();
        let second_change = first_change + 1.0 + (schedule_generator.unit() * 40.0).floor();
        let schedule = TransmissionSchedule::new(&[
            (first_change, schedule_generator.unit() * 2.0),
            (second_change, schedule_generator.unit() * 2.0),
        ])
        .unwrap();

        let total = a + b + c;
        let sir0 = SirState {
            susceptible: POPULATION * a / total,
            infected: POPULATION * b / total,
            recovered: POPULATION * c / total,
        };
        let total = a + b + c + d;
        let seir0 = SeirState {
            susceptible: POPULATION * a / total,
            exposed: POPULATION * d / total,
            infected: POPULATION * b / total,
            recovered: POPULATION * c / total,
        };
        let sis0 = SisState {
            susceptible: POPULATION * a / (a + b),
            infected: POPULATION * b / (a + b),
        };

        let sir = |m: f64| SirParameters {
            beta_per_day: beta * m,
            gamma_per_day: gamma,
            mu_per_day: 0.0,
        };
        scheduled_row!(
            evidence,
            0,
            "SIR",
            simulate_sir,
            sir0,
            sir,
            schedule,
            duration,
            sir_entries
        );
        let seir = |m: f64| SeirParameters {
            beta_per_day: beta * m,
            sigma_per_day: sigma,
            gamma_per_day: gamma,
            mu_per_day: 0.0,
        };
        scheduled_row!(
            evidence,
            1,
            "SEIR",
            simulate_seir,
            seir0,
            seir,
            schedule,
            duration,
            seir_entries
        );
        let sis = |m: f64| SisParameters {
            beta_per_day: beta * m,
            gamma_per_day: gamma,
        };
        scheduled_row!(
            evidence,
            2,
            "SIS",
            simulate_sis,
            sis0,
            sis,
            schedule,
            duration,
            sis_entries
        );
        let sirs = |m: f64| SirsParameters {
            beta_per_day: beta * m,
            gamma_per_day: gamma,
            omega_per_day: omega,
            mu_per_day: 0.0,
        };
        scheduled_row!(
            evidence,
            3,
            "SIRS",
            simulate_sirs,
            sir0,
            sirs,
            schedule,
            duration,
            sir_entries
        );
        let seirs = |m: f64| SeirsParameters {
            beta_per_day: beta * m,
            sigma_per_day: sigma,
            gamma_per_day: gamma,
            omega_per_day: omega,
            mu_per_day: 0.0,
        };
        scheduled_row!(
            evidence,
            4,
            "SEIRS",
            simulate_seirs,
            seir0,
            seirs,
            schedule,
            duration,
            seir_entries
        );
    }
    evidence
}

#[test]
#[ignore = "minutes in release mode; run with --release -- --ignored --nocapture"]
fn stability_evidence_with_schedules() {
    let evidence = gather_scheduled(250_000);
    let [sir, seir, sis, sirs, seirs] = evidence.accepted;
    println!(
        "with schedules: accepted SIR runs: {sir}, accepted SEIR runs: {seir}, \
         accepted SIS runs: {sis}, accepted SIRS runs: {sirs}, \
         accepted SEIRS runs: {seirs}, flagged: {}",
        evidence.flagged.len()
    );
    // Enough accepted runs per model that a pass means something.
    assert!(
        evidence.accepted.iter().all(|&count| count >= 5_000),
        "{evidence:?}"
    );
    assert!(evidence.flagged.is_empty(), "{:#?}", evidence.flagged);
}

/// Runs a model coarse and fine with the vaccination schedule `$schedule`,
/// counts the run as accepted when both succeed, and records it as flagged
/// per `scheduled_run_flagged`.
macro_rules! vaccinated_row {
    ($evidence:expr, $index:expr, $label:expr, $simulate:ident, $initial:expr, $parameters:expr,
     $schedule:expr, $duration:expr, $entries:expr) => {{
        let with = |step: f64| {
            SimulationSettings::new($duration, step)
                .unwrap()
                .with_vaccination_schedule($schedule.clone())
                .unwrap()
        };
        // The fine run is made only for accepted coarse runs: most draws are
        // rejected by the stability limit, and the fine run is the expensive part.
        if let Ok(run) = $simulate($parameters, $initial, with(1.0)) {
            if let Ok(reference) = $simulate($parameters, $initial, with(1.0 / 64.0)) {
                $evidence.accepted[$index] += 1;
                let local = |state, start: f64, step: f64| {
                    let rate =
                        VaccinationSchedule::new(&[(0.0, $schedule.rate_at(start))]).unwrap();
                    $simulate(
                        $parameters,
                        state,
                        SimulationSettings::new(step, step / 64.0)
                            .unwrap()
                            .with_vaccination_schedule(rate)
                            .unwrap(),
                    )
                    .map(|result| result.trajectory)
                };
                if scheduled_run_flagged(
                    &run.trajectory,
                    reference.trajectory.last().unwrap(),
                    $entries,
                    local,
                ) {
                    $evidence.flagged.push(format!(
                        "{} {:?} {:?} {:?} duration {}",
                        $label, $parameters, $initial, $schedule, $duration
                    ));
                }
            }
        }
    }};
}

#[derive(Debug, Default)]
struct VaccinatedEvidence {
    /// Accepted runs of SIR, SEIR, SIRS and SEIRS, in that order.
    accepted: [u32; 4],
    flagged: Vec<String>,
}

/// One random configuration for the vaccination evidence: the draws of
/// `gather` from `generator` and `omega_generator`, and a two-change
/// vaccination schedule from `schedule_generator`: the first change on a whole
/// day from 0 to the end of the run, the second 1 to 40 days later, so both on
/// the one-day and 1/64-day grids, with rates in `[0, 2)` per day.
struct VaccinatedDraw {
    beta: f64,
    sigma: f64,
    gamma: f64,
    omega: f64,
    duration: f64,
    schedule: VaccinationSchedule,
    /// The two `(day, value)` changes the schedule was built from.
    changes: [(f64, f64); 2],
    sir0: SirState,
    seir0: SeirState,
    sis0: SisState,
}

fn draw_vaccinated(
    generator: &mut Generator,
    omega_generator: &mut Generator,
    schedule_generator: &mut Generator,
) -> VaccinatedDraw {
    let beta = generator.unit() * 2.1;
    let sigma = (generator.unit() * 2.1).max(1e-3);
    let gamma = (generator.unit() * 2.1).max(1e-3);
    let mut duration = 2.0 + (generator.unit() * 40.0).floor();
    if generator.unit() < 0.3 {
        duration += generator.unit();
    }
    let (a, b, c, d) = (
        generator.unit(),
        generator.unit(),
        generator.unit() * 0.2,
        generator.unit(),
    );
    let omega = (omega_generator.unit() * 2.1).max(1e-3);
    let first_change = (schedule_generator.unit() * duration).floor();
    let second_change = first_change + 1.0 + (schedule_generator.unit() * 40.0).floor();
    let changes = [
        (first_change, schedule_generator.unit() * 2.0),
        (second_change, schedule_generator.unit() * 2.0),
    ];
    let schedule = VaccinationSchedule::new(&changes).unwrap();

    let total = a + b + c;
    let sir0 = SirState {
        susceptible: POPULATION * a / total,
        infected: POPULATION * b / total,
        recovered: POPULATION * c / total,
    };
    let total = a + b + c + d;
    let seir0 = SeirState {
        susceptible: POPULATION * a / total,
        exposed: POPULATION * d / total,
        infected: POPULATION * b / total,
        recovered: POPULATION * c / total,
    };
    let sis0 = SisState {
        susceptible: POPULATION * a / (a + b),
        infected: POPULATION * b / (a + b),
    };
    VaccinatedDraw {
        beta,
        sigma,
        gamma,
        omega,
        duration,
        schedule,
        changes,
        sir0,
        seir0,
        sis0,
    }
}

/// As `gather`, for runs with a vaccination schedule (see `draw_vaccinated`).
/// The stability limit must then hold with the vaccination rate in force
/// counted in the model's fastest rate. SIS has no immune compartment and
/// rejects vaccination.
///
/// SIR, SEIR and SIRS repeat `gather`'s draws (generators 42 and 7, and 13 for
/// the schedule), `configurations` of them. SEIRS sums four rates, so with a
/// vaccination rate on top only about one draw in 200 is accepted; it gets its
/// own `seirs_configurations` draws from generators 101, 103 and 107, so that
/// enough of its runs are accepted without changing the other rows.
fn gather_vaccinated(configurations: u32, seirs_configurations: u32) -> VaccinatedEvidence {
    let mut generator = Generator(42);
    let mut omega_generator = Generator(7);
    let mut schedule_generator = Generator(13);
    let mut evidence = VaccinatedEvidence::default();
    for _ in 0..configurations {
        let draw = draw_vaccinated(
            &mut generator,
            &mut omega_generator,
            &mut schedule_generator,
        );
        let (schedule, duration) = (&draw.schedule, draw.duration);
        let sir = SirParameters {
            beta_per_day: draw.beta,
            gamma_per_day: draw.gamma,
            mu_per_day: 0.0,
        };
        vaccinated_row!(
            evidence,
            0,
            "SIR",
            simulate_sir,
            draw.sir0,
            sir,
            schedule,
            duration,
            sir_entries
        );
        let seir = SeirParameters {
            beta_per_day: draw.beta,
            sigma_per_day: draw.sigma,
            gamma_per_day: draw.gamma,
            mu_per_day: 0.0,
        };
        vaccinated_row!(
            evidence,
            1,
            "SEIR",
            simulate_seir,
            draw.seir0,
            seir,
            schedule,
            duration,
            seir_entries
        );
        let sirs = SirsParameters {
            beta_per_day: draw.beta,
            gamma_per_day: draw.gamma,
            omega_per_day: draw.omega,
            mu_per_day: 0.0,
        };
        vaccinated_row!(
            evidence,
            2,
            "SIRS",
            simulate_sirs,
            draw.sir0,
            sirs,
            schedule,
            duration,
            sir_entries
        );
    }

    let mut generator = Generator(101);
    let mut omega_generator = Generator(103);
    let mut schedule_generator = Generator(107);
    for _ in 0..seirs_configurations {
        let draw = draw_vaccinated(
            &mut generator,
            &mut omega_generator,
            &mut schedule_generator,
        );
        let (schedule, duration) = (&draw.schedule, draw.duration);
        let seirs = SeirsParameters {
            beta_per_day: draw.beta,
            sigma_per_day: draw.sigma,
            gamma_per_day: draw.gamma,
            omega_per_day: draw.omega,
            mu_per_day: 0.0,
        };
        vaccinated_row!(
            evidence,
            3,
            "SEIRS",
            simulate_seirs,
            draw.seir0,
            seirs,
            schedule,
            duration,
            seir_entries
        );
    }
    evidence
}

#[test]
#[ignore = "minutes in release mode; run with --release -- --ignored --nocapture"]
fn stability_evidence_with_vaccination() {
    let evidence = gather_vaccinated(250_000, 2_000_000);
    let [sir, seir, sirs, seirs] = evidence.accepted;
    println!(
        "with vaccination: accepted SIR runs: {sir}, accepted SEIR runs: {seir}, \
         accepted SIRS runs: {sirs}, accepted SEIRS runs: {seirs}, flagged: {}",
        evidence.flagged.len()
    );
    // Enough accepted runs per model that a pass means something.
    assert!(
        evidence.accepted.iter().all(|&count| count >= 5_000),
        "{evidence:?}"
    );
    assert!(evidence.flagged.is_empty(), "{:#?}", evidence.flagged);
}

/// What one adaptive run did wrong, if anything.
struct AdaptiveCheck {
    /// An entry moved against the exact flow over a recorded interval, or a
    /// recorded entry misses the fine run by more than 0.1 N.
    flagged: bool,
    /// Largest difference from the fine run over all recorded entries, as a
    /// fraction of N.
    largest_difference: f64,
}

/// Compares an adaptive run with a fine fixed-step run that records the same
/// times. Every observation of the adaptive run that falls between two of its
/// steps is interpolated, so this is also what checks the interpolation.
///
/// `local(state, start day, interval)` is the exact flow over one recorded
/// interval with the parameters in force at its start. An interval that
/// contains a day of `change_days` is not a constant-parameter run, so the
/// direction rule skips it; the comparison with the fine run still covers it.
fn check_adaptive_run<S: Copy, const K: usize>(
    run: &[Observation<S>],
    fine: &[Observation<S>],
    change_days: &[f64],
    entries: fn(&Observation<S>) -> [f64; K],
    local: impl Fn(S, f64, f64) -> Result<Vec<Observation<S>>, SimulationError>,
) -> AdaptiveCheck {
    assert_eq!(run.len(), fine.len());
    let mut largest_difference = 0.0_f64;
    for (observation, reference) in run.iter().zip(fine) {
        assert_eq!(observation.time_days, reference.time_days);
        let (values, exact) = (entries(observation), entries(reference));
        for entry in 0..K {
            largest_difference =
                largest_difference.max((values[entry] - exact[entry]).abs() / POPULATION);
        }
    }
    let wrong_direction = run.windows(2).any(|pair| {
        let (start, end) = (pair[0].time_days, pair[1].time_days);
        if change_days.iter().any(|&day| start < day && day < end) {
            return false;
        }
        // A start with a tolerated negative value is not a valid state.
        let Ok(exact) = local(pair[0].state, start, end - start) else {
            return false;
        };
        let exact: Vec<_> = exact.iter().map(entries).collect();
        against_exact_flow(entries(&pair[0]), entries(&pair[1]), &exact)
    });
    AdaptiveCheck {
        flagged: wrong_direction || largest_difference > MAX_INCIDENCE_ERROR,
        largest_difference,
    }
}

/// At most this many flagged and failed runs are kept with their details.
const KEPT_LINES: usize = 20;

#[derive(Debug, Default)]
struct AdaptiveEvidence {
    /// Runs per model that completed: SIR, SEIR, SIS, SIRS, SEIRS.
    completed: [u32; 5],
    /// Runs per model that are qualitatively wrong, and the first of them.
    flagged: [u32; 5],
    flagged_lines: Vec<String>,
    /// Runs per model that returned an error, and the first of them. State
    /// checks are enforced inside the library, so an error is a failed check.
    failed: [u32; 5],
    failed_lines: Vec<String>,
    /// Largest difference from the fine run, as a fraction of N, per model,
    /// and the run it occurred in.
    largest_difference: [f64; 5],
    largest_difference_run: [String; 5],
    accepted_steps: u64,
    rejected_steps: u64,
    /// Draws whose fine reference run failed; not evidence about the solver.
    skipped: u32,
}

const MODELS: [&str; 5] = ["SIR", "SEIR", "SIS", "SIRS", "SEIRS"];

/// Runs one model adaptively at the default tolerances with daily records,
/// and again with RK4 at 1/64 day recording the same times, and tallies the
/// comparison. `attach` adds the draw's schedule, if any, to both.
#[allow(clippy::too_many_arguments)]
fn adaptive_row<P: Copy + std::fmt::Debug, S: Copy + std::fmt::Debug, const K: usize>(
    evidence: &mut AdaptiveEvidence,
    index: usize,
    simulate: fn(P, S, SimulationSettings) -> Result<SimulationResult<S>, SimulationError>,
    parameters: P,
    initial: S,
    duration: f64,
    attach: &dyn Fn(SimulationSettings) -> SimulationSettings,
    changes: &[(f64, f64)],
    entries: fn(&Observation<S>) -> [f64; K],
    local: &dyn Fn(S, f64, f64) -> Result<Vec<Observation<S>>, SimulationError>,
) {
    let describe = || {
        format!(
            "{} {parameters:?} {initial:?} changes {changes:?} duration {duration}",
            MODELS[index]
        )
    };
    let fine = SimulationSettings::new(duration, 1.0 / 64.0)
        .unwrap()
        .with_record_every(64)
        .unwrap();
    let Ok(fine) = simulate(parameters, initial, attach(fine)) else {
        evidence.skipped += 1;
        return;
    };
    let adaptive = SimulationSettings::adaptive(duration, 1.0).unwrap();
    let run = match simulate(parameters, initial, attach(adaptive)) {
        Ok(run) => run,
        Err(error) => {
            evidence.failed[index] += 1;
            if evidence.failed_lines.len() < KEPT_LINES {
                evidence
                    .failed_lines
                    .push(format!("{error:?}: {}", describe()));
            }
            return;
        }
    };
    evidence.completed[index] += 1;
    evidence.accepted_steps += run.diagnostics.steps_executed as u64;
    evidence.rejected_steps += run.diagnostics.rejected_steps as u64;
    let change_days: Vec<f64> = changes.iter().map(|&(day, _)| day).collect();
    let check = check_adaptive_run(
        &run.trajectory,
        &fine.trajectory,
        &change_days,
        entries,
        local,
    );
    if check.largest_difference > evidence.largest_difference[index] {
        evidence.largest_difference[index] = check.largest_difference;
        evidence.largest_difference_run[index] = describe();
    }
    if check.flagged {
        evidence.flagged[index] += 1;
        if evidence.flagged_lines.len() < KEPT_LINES {
            evidence.flagged_lines.push(format!(
                "largest difference {:.3e} N: {}",
                check.largest_difference,
                describe()
            ));
        }
    }
}

/// Which schedule an adaptive evidence run carries.
#[derive(Clone, Copy, PartialEq)]
enum Scheduled {
    Nothing,
    Transmission,
    Vaccination,
}

/// The stability evidence for the adaptive solver: `configurations` draws of
/// `draw_vaccinated`, whose rates, durations and initial states are those of
/// `gather` (generators 42 and 7), each run adaptively at the default
/// tolerances with one record a day and compared with RK4 at 1/64 day.
///
/// With a schedule, the draw's two changes are used as transmission
/// multipliers or as vaccination rates, both in `[0, 2)`, and **every change
/// day is moved half a day later**. It then falls inside a recording
/// interval and off the one-day grid, so the solver must stop between two
/// records, while a day of `k + 0.5` is still on the fine run's grid. SIS
/// rejects vaccination and is left out of that case.
///
/// No draw is rejected for stability: an adaptive run has no step to reject.
/// Every run must complete, pass the state checks enforced in the library on
/// accepted steps and on interpolated observations, and stay unflagged.
fn gather_adaptive(configurations: u32, scheduled: Scheduled) -> AdaptiveEvidence {
    let mut generator = Generator(42);
    let mut omega_generator = Generator(7);
    let mut schedule_generator = Generator(match scheduled {
        Scheduled::Transmission => 11,
        _ => 13,
    });
    let mut evidence = AdaptiveEvidence::default();
    for _ in 0..configurations {
        let draw = draw_vaccinated(
            &mut generator,
            &mut omega_generator,
            &mut schedule_generator,
        );
        let duration = draw.duration;
        let changes: Vec<(f64, f64)> = match scheduled {
            Scheduled::Nothing => Vec::new(),
            _ => draw
                .changes
                .iter()
                .map(|&(day, value)| (day + 0.5, value))
                .collect(),
        };
        let transmission = (scheduled == Scheduled::Transmission)
            .then(|| TransmissionSchedule::new(&changes).unwrap());
        let vaccination = (scheduled == Scheduled::Vaccination)
            .then(|| VaccinationSchedule::new(&changes).unwrap());
        let attach = |settings: SimulationSettings| {
            let settings = match &transmission {
                Some(schedule) => settings
                    .with_transmission_schedule(schedule.clone())
                    .unwrap(),
                None => settings,
            };
            match &vaccination {
                Some(schedule) => settings
                    .with_vaccination_schedule(schedule.clone())
                    .unwrap(),
                None => settings,
            }
        };
        // Parameters in force on a day: beta scaled by the multiplier, and
        // the settings of a one-interval run at the vaccination rate.
        let multiplier_at = |day: f64| {
            transmission
                .as_ref()
                .map_or(1.0, |schedule| schedule.multiplier_at(day))
        };
        let local_settings = |start: f64, step: f64| {
            let settings = SimulationSettings::new(step, step / 64.0).unwrap();
            match &vaccination {
                Some(schedule) => settings
                    .with_vaccination_schedule(
                        VaccinationSchedule::new(&[(0.0, schedule.rate_at(start))]).unwrap(),
                    )
                    .unwrap(),
                None => settings,
            }
        };

        let sir = |multiplier: f64| SirParameters {
            beta_per_day: draw.beta * multiplier,
            gamma_per_day: draw.gamma,
            mu_per_day: 0.0,
        };
        adaptive_row(
            &mut evidence,
            0,
            simulate_sir,
            sir(1.0),
            draw.sir0,
            duration,
            &attach,
            &changes,
            sir_entries,
            &|state, start, step| {
                simulate_sir(
                    sir(multiplier_at(start)),
                    state,
                    local_settings(start, step),
                )
                .map(|result| result.trajectory)
            },
        );
        let seir = |multiplier: f64| SeirParameters {
            beta_per_day: draw.beta * multiplier,
            sigma_per_day: draw.sigma,
            gamma_per_day: draw.gamma,
            mu_per_day: 0.0,
        };
        adaptive_row(
            &mut evidence,
            1,
            simulate_seir,
            seir(1.0),
            draw.seir0,
            duration,
            &attach,
            &changes,
            seir_entries,
            &|state, start, step| {
                simulate_seir(
                    seir(multiplier_at(start)),
                    state,
                    local_settings(start, step),
                )
                .map(|result| result.trajectory)
            },
        );
        if scheduled != Scheduled::Vaccination {
            let sis = |multiplier: f64| SisParameters {
                beta_per_day: draw.beta * multiplier,
                gamma_per_day: draw.gamma,
            };
            adaptive_row(
                &mut evidence,
                2,
                simulate_sis,
                sis(1.0),
                draw.sis0,
                duration,
                &attach,
                &changes,
                sis_entries,
                &|state, start, step| {
                    simulate_sis(
                        sis(multiplier_at(start)),
                        state,
                        local_settings(start, step),
                    )
                    .map(|result| result.trajectory)
                },
            );
        }
        let sirs = |multiplier: f64| SirsParameters {
            beta_per_day: draw.beta * multiplier,
            gamma_per_day: draw.gamma,
            omega_per_day: draw.omega,
            mu_per_day: 0.0,
        };
        adaptive_row(
            &mut evidence,
            3,
            simulate_sirs,
            sirs(1.0),
            draw.sir0,
            duration,
            &attach,
            &changes,
            sir_entries,
            &|state, start, step| {
                simulate_sirs(
                    sirs(multiplier_at(start)),
                    state,
                    local_settings(start, step),
                )
                .map(|result| result.trajectory)
            },
        );
        let seirs = |multiplier: f64| SeirsParameters {
            beta_per_day: draw.beta * multiplier,
            sigma_per_day: draw.sigma,
            gamma_per_day: draw.gamma,
            omega_per_day: draw.omega,
            mu_per_day: 0.0,
        };
        adaptive_row(
            &mut evidence,
            4,
            simulate_seirs,
            seirs(1.0),
            draw.seir0,
            duration,
            &attach,
            &changes,
            seir_entries,
            &|state, start, step| {
                simulate_seirs(
                    seirs(multiplier_at(start)),
                    state,
                    local_settings(start, step),
                )
                .map(|result| result.trajectory)
            },
        );
    }
    evidence
}

/// Prints the evidence, then requires that no run failed or was flagged and
/// that nearly every draw of every model in `models` completed.
fn report_adaptive(label: &str, evidence: &AdaptiveEvidence, models: &[usize]) {
    for &model in models {
        println!(
            "{label}: {} completed {}, flagged {}, failed {}, largest difference {:.1e} N",
            MODELS[model],
            evidence.completed[model],
            evidence.flagged[model],
            evidence.failed[model],
            evidence.largest_difference[model]
        );
        println!("  in {}", evidence.largest_difference_run[model]);
    }
    println!(
        "{label}: rejected steps / accepted steps = {:.4}, fine runs skipped: {}",
        evidence.rejected_steps as f64 / evidence.accepted_steps as f64,
        evidence.skipped
    );
    assert!(
        evidence.failed.iter().all(|&count| count == 0),
        "{:#?}",
        evidence.failed_lines
    );
    assert!(
        evidence.flagged.iter().all(|&count| count == 0),
        "{:#?}",
        evidence.flagged_lines
    );
    // Enough completed runs per model that a pass means something.
    assert!(
        models
            .iter()
            .all(|&model| evidence.completed[model] >= 240_000),
        "{:?}",
        evidence.completed
    );
}

#[test]
#[ignore = "minutes in release mode; run with --release -- --ignored --nocapture"]
fn adaptive_evidence() {
    let evidence = gather_adaptive(250_000, Scheduled::Nothing);
    report_adaptive("adaptive", &evidence, &[0, 1, 2, 3, 4]);
}

#[test]
#[ignore = "minutes in release mode; run with --release -- --ignored --nocapture"]
fn adaptive_evidence_with_schedules() {
    let evidence = gather_adaptive(250_000, Scheduled::Transmission);
    report_adaptive("adaptive with schedules", &evidence, &[0, 1, 2, 3, 4]);
}

#[test]
#[ignore = "minutes in release mode; run with --release -- --ignored --nocapture"]
fn adaptive_evidence_with_vaccination() {
    let evidence = gather_adaptive(250_000, Scheduled::Vaccination);
    report_adaptive("adaptive with vaccination", &evidence, &[0, 1, 3, 4]);
}

/// Tolerances of the reference runs for seasonal forcing, which has no
/// fixed-step solver to compare with.
fn forcing_reference(duration: f64, record_interval: f64) -> SimulationSettings {
    SimulationSettings::adaptive(duration, record_interval)
        .unwrap()
        .with_tolerances(1e-12, 1e-15)
        .unwrap()
        .with_max_steps(10_000_000)
        .unwrap()
}

/// As `adaptive_row`, for a forced run: the reference is the same run at
/// rtol 1e-12, and the exact flow over a recorded day is a run at that
/// tolerance from the recorded state, with the forcing seen from that day
/// (its peak day moved back by the day) and 64 records.
#[allow(clippy::too_many_arguments)]
fn forced_row<P: Copy + std::fmt::Debug, S: Copy + std::fmt::Debug, const K: usize>(
    evidence: &mut AdaptiveEvidence,
    index: usize,
    simulate: fn(P, S, SimulationSettings) -> Result<SimulationResult<S>, SimulationError>,
    parameters: P,
    initial: S,
    duration: f64,
    forcing: SeasonalForcing,
    entries: fn(&Observation<S>) -> [f64; K],
) {
    let with =
        |settings: SimulationSettings, forcing| settings.with_seasonal_forcing(forcing).unwrap();
    let describe = || {
        format!(
            "{} {parameters:?} {initial:?} {forcing:?} duration {duration}",
            MODELS[index]
        )
    };
    let Ok(fine) = simulate(
        parameters,
        initial,
        with(forcing_reference(duration, 1.0), forcing),
    ) else {
        evidence.skipped += 1;
        return;
    };
    let run = match simulate(
        parameters,
        initial,
        with(
            SimulationSettings::adaptive(duration, 1.0).unwrap(),
            forcing,
        ),
    ) {
        Ok(run) => run,
        Err(error) => {
            evidence.failed[index] += 1;
            if evidence.failed_lines.len() < KEPT_LINES {
                evidence
                    .failed_lines
                    .push(format!("{error:?}: {}", describe()));
            }
            return;
        }
    };
    evidence.completed[index] += 1;
    evidence.accepted_steps += run.diagnostics.steps_executed as u64;
    evidence.rejected_steps += run.diagnostics.rejected_steps as u64;
    let local = |state, start: f64, interval: f64| {
        let seen = SeasonalForcing::new(
            forcing.amplitude(),
            forcing.period_days(),
            forcing.peak_day() - start,
        )
        .unwrap();
        simulate(
            parameters,
            state,
            with(forcing_reference(interval, interval / 64.0), seen),
        )
        .map(|result| result.trajectory)
    };
    let check = check_adaptive_run(&run.trajectory, &fine.trajectory, &[], entries, local);
    if check.largest_difference > evidence.largest_difference[index] {
        evidence.largest_difference[index] = check.largest_difference;
        evidence.largest_difference_run[index] = describe();
    }
    if check.flagged {
        evidence.flagged[index] += 1;
        if evidence.flagged_lines.len() < KEPT_LINES {
            evidence.flagged_lines.push(format!(
                "largest difference {:.3e} N: {}",
                check.largest_difference,
                describe()
            ));
        }
    }
}

/// The stability evidence for seasonal forcing: `configurations` of
/// `gather`'s draws (generators 42 and 7: rates, durations, initial states,
/// `omega`), each with a forcing from generator 19, drawn in this order:
/// amplitude in `[0, 1)`, period in `[2, 400)` days, peak day in
/// `[0, period)`. Short periods matter: a period of a few days is where a
/// limit on rates alone could fail, and the design study
/// (`design/027-seasonal-forcing.md`) found 14 such fixed-step runs flagged,
/// which is why forcing is adaptive only. All five models, without births
/// and deaths. Each run is adaptive at the default tolerances with one
/// record a day, against the same run at rtol 1e-12.
fn gather_forced(configurations: u32) -> AdaptiveEvidence {
    let mut generator = Generator(42);
    let mut omega_generator = Generator(7);
    let mut forcing_generator = Generator(19);
    let mut evidence = AdaptiveEvidence::default();
    for _ in 0..configurations {
        let beta = generator.unit() * 2.1;
        let sigma = (generator.unit() * 2.1).max(1e-3);
        let gamma = (generator.unit() * 2.1).max(1e-3);
        let mut duration = 2.0 + (generator.unit() * 40.0).floor();
        if generator.unit() < 0.3 {
            duration += generator.unit();
        }
        let (a, b, c, d) = (
            generator.unit(),
            generator.unit(),
            generator.unit() * 0.2,
            generator.unit(),
        );
        let omega = (omega_generator.unit() * 2.1).max(1e-3);
        let amplitude = forcing_generator.unit();
        let period_days = 2.0 + forcing_generator.unit() * 398.0;
        let peak_day = forcing_generator.unit() * period_days;
        let forcing = SeasonalForcing::new(amplitude, period_days, peak_day).unwrap();

        let total = a + b + c;
        let sir0 = SirState {
            susceptible: POPULATION * a / total,
            infected: POPULATION * b / total,
            recovered: POPULATION * c / total,
        };
        let total = a + b + c + d;
        let seir0 = SeirState {
            susceptible: POPULATION * a / total,
            exposed: POPULATION * d / total,
            infected: POPULATION * b / total,
            recovered: POPULATION * c / total,
        };
        let sis0 = SisState {
            susceptible: POPULATION * a / (a + b),
            infected: POPULATION * b / (a + b),
        };
        let e = &mut evidence;
        forced_row(
            e,
            0,
            simulate_sir,
            SirParameters {
                beta_per_day: beta,
                gamma_per_day: gamma,
                mu_per_day: 0.0,
            },
            sir0,
            duration,
            forcing,
            sir_entries,
        );
        forced_row(
            e,
            1,
            simulate_seir,
            SeirParameters {
                beta_per_day: beta,
                sigma_per_day: sigma,
                gamma_per_day: gamma,
                mu_per_day: 0.0,
            },
            seir0,
            duration,
            forcing,
            seir_entries,
        );
        forced_row(
            e,
            2,
            simulate_sis,
            SisParameters {
                beta_per_day: beta,
                gamma_per_day: gamma,
            },
            sis0,
            duration,
            forcing,
            sis_entries,
        );
        forced_row(
            e,
            3,
            simulate_sirs,
            SirsParameters {
                beta_per_day: beta,
                gamma_per_day: gamma,
                omega_per_day: omega,
                mu_per_day: 0.0,
            },
            sir0,
            duration,
            forcing,
            sir_entries,
        );
        forced_row(
            e,
            4,
            simulate_seirs,
            SeirsParameters {
                beta_per_day: beta,
                sigma_per_day: sigma,
                gamma_per_day: gamma,
                omega_per_day: omega,
                mu_per_day: 0.0,
            },
            seir0,
            duration,
            forcing,
            seir_entries,
        );
    }
    evidence
}

#[test]
#[ignore = "minutes in release mode; run with --release -- --ignored --nocapture"]
fn adaptive_evidence_with_seasonal_forcing() {
    let draws = std::env::var("EVIDENCE_DRAWS").map_or(250_000, |n| n.parse().unwrap());
    let evidence = gather_forced(draws);
    report_adaptive(
        "adaptive with seasonal forcing",
        &evidence,
        &[0, 1, 2, 3, 4],
    );
}

/// Runs a model coarse and fine without a schedule, counts the run as
/// accepted when both succeed, and records it as flagged per
/// `scheduled_run_flagged`.
macro_rules! vital_row {
    ($evidence:expr, $index:expr, $label:expr, $simulate:ident, $initial:expr, $parameters:expr,
     $duration:expr, $entries:expr) => {{
        let with = |step: f64| SimulationSettings::new($duration, step).unwrap();
        // The fine run is made only for accepted coarse runs: most draws are
        // rejected by the stability limit, and the fine run is the expensive part.
        if let Ok(run) = $simulate($parameters, $initial, with(1.0)) {
            if let Ok(reference) = $simulate($parameters, $initial, with(1.0 / 64.0)) {
                $evidence.accepted[$index] += 1;
                let local = |state, _start: f64, step: f64| {
                    $simulate(
                        $parameters,
                        state,
                        SimulationSettings::new(step, step / 64.0).unwrap(),
                    )
                    .map(|result| result.trajectory)
                };
                if scheduled_run_flagged(
                    &run.trajectory,
                    reference.trajectory.last().unwrap(),
                    $entries,
                    local,
                ) {
                    $evidence.flagged.push(format!(
                        "{} {:?} {:?} duration {}",
                        $label, $parameters, $initial, $duration
                    ));
                }
            }
        }
    }};
}

/// A birth and death rate per day: half the draws in `[0, 2.1)` like the
/// other rates, half in `[0, 0.01)`, the range of real populations.
fn draw_mu(generator: &mut Generator) -> f64 {
    let (large, value) = (generator.unit() < 0.5, generator.unit());
    if large { value * 2.1 } else { value * 0.01 }
}

/// As `gather`, for runs with births and deaths at a rate `mu` from
/// `draw_mu`. The stability limit must then hold with `mu` counted in every
/// outflow, and SIR and SEIR take the limits of SIRS and SEIRS, because
/// their recovered return to the susceptible pool through death and birth.
/// SIS has no such rate.
///
/// The draws are `draw_vaccinated`'s, without its schedule: generators 42, 7
/// and 13, and 17 for `mu`, for SIR, SEIR and SIRS. SEIRS sums five terms, so
/// too few of those draws are accepted; it gets its own
/// `seirs_configurations` draws from generators 101, 103, 107 and 109.
fn gather_with_births_and_deaths(
    configurations: u32,
    seirs_configurations: u32,
) -> VaccinatedEvidence {
    let mut generator = Generator(42);
    let mut omega_generator = Generator(7);
    let mut schedule_generator = Generator(13);
    let mut mu_generator = Generator(17);
    let mut evidence = VaccinatedEvidence::default();
    for _ in 0..configurations {
        let draw = draw_vaccinated(
            &mut generator,
            &mut omega_generator,
            &mut schedule_generator,
        );
        let (mu, duration) = (draw_mu(&mut mu_generator), draw.duration);
        let sir = SirParameters {
            beta_per_day: draw.beta,
            gamma_per_day: draw.gamma,
            mu_per_day: mu,
        };
        vital_row!(
            evidence,
            0,
            "SIR",
            simulate_sir,
            draw.sir0,
            sir,
            duration,
            sir_entries
        );
        let seir = SeirParameters {
            beta_per_day: draw.beta,
            sigma_per_day: draw.sigma,
            gamma_per_day: draw.gamma,
            mu_per_day: mu,
        };
        vital_row!(
            evidence,
            1,
            "SEIR",
            simulate_seir,
            draw.seir0,
            seir,
            duration,
            seir_entries
        );
        let sirs = SirsParameters {
            beta_per_day: draw.beta,
            gamma_per_day: draw.gamma,
            omega_per_day: draw.omega,
            mu_per_day: mu,
        };
        vital_row!(
            evidence,
            2,
            "SIRS",
            simulate_sirs,
            draw.sir0,
            sirs,
            duration,
            sir_entries
        );
    }

    let mut generator = Generator(101);
    let mut omega_generator = Generator(103);
    let mut schedule_generator = Generator(107);
    let mut mu_generator = Generator(109);
    for _ in 0..seirs_configurations {
        let draw = draw_vaccinated(
            &mut generator,
            &mut omega_generator,
            &mut schedule_generator,
        );
        let (mu, duration) = (draw_mu(&mut mu_generator), draw.duration);
        let seirs = SeirsParameters {
            beta_per_day: draw.beta,
            sigma_per_day: draw.sigma,
            gamma_per_day: draw.gamma,
            omega_per_day: draw.omega,
            mu_per_day: mu,
        };
        vital_row!(
            evidence,
            3,
            "SEIRS",
            simulate_seirs,
            draw.seir0,
            seirs,
            duration,
            seir_entries
        );
    }
    evidence
}

#[test]
#[ignore = "minutes in release mode; run with --release -- --ignored --nocapture"]
fn stability_evidence_with_births_and_deaths() {
    let evidence = gather_with_births_and_deaths(250_000, 2_000_000);
    let [sir, seir, sirs, seirs] = evidence.accepted;
    println!(
        "with births and deaths: accepted SIR runs: {sir}, accepted SEIR runs: {seir}, \
         accepted SIRS runs: {sirs}, accepted SEIRS runs: {seirs}, flagged: {}",
        evidence.flagged.len()
    );
    // Enough accepted runs per model that a pass means something.
    assert!(
        evidence.accepted.iter().all(|&count| count >= 5_000),
        "{evidence:?}"
    );
    assert!(evidence.flagged.is_empty(), "{:#?}", evidence.flagged);
}

/// SIRV and SIRSV compartments and both counts of an observation.
fn sirv_entries(observation: &Observation<SirvState>) -> [f64; 6] {
    let state = observation.state;
    [
        state.susceptible,
        state.infected,
        state.recovered,
        state.vaccinated,
        observation.cumulative_infections,
        observation.cumulative_vaccinations,
    ]
}

/// SEIRV and SEIRSV compartments and both counts of an observation.
fn seirv_entries(observation: &Observation<SeirvState>) -> [f64; 7] {
    let state = observation.state;
    [
        state.susceptible,
        state.exposed,
        state.infected,
        state.recovered,
        state.vaccinated,
        observation.cumulative_infections,
        observation.cumulative_vaccinations,
    ]
}

const VACCINE_MODELS: [&str; 4] = ["SIRV", "SEIRV", "SIRSV", "SEIRSV"];

#[derive(Debug, Default)]
struct VaccineEvidence {
    /// Runs the stability limit accepts and that complete, per model.
    accepted: [u32; 4],
    flagged: [u32; 4],
    /// Runs the stability limit accepts that end in a state-check error:
    /// an error, not a wrong result. Reported, not asserted.
    failed: [u32; 4],
    /// Adaptive tables: the largest difference from the reference, as a
    /// fraction of N.
    largest_difference: [f64; 4],
    lines: Vec<String>,
}

/// One fixed-step row: step 1 day against 1/64 day with the draw's
/// vaccination schedule, flagged per `scheduled_run_flagged`. A coarse run
/// rejected with `TimeStepTooLarge` is not counted; any other error counts
/// as failed.
#[allow(clippy::too_many_arguments)]
fn vaccine_row<P: Copy + std::fmt::Debug, S: Copy + std::fmt::Debug, const K: usize>(
    evidence: &mut VaccineEvidence,
    index: usize,
    simulate: fn(P, S, SimulationSettings) -> Result<SimulationResult<S>, SimulationError>,
    parameters: P,
    initial: S,
    schedule: &VaccinationSchedule,
    duration: f64,
    entries: fn(&Observation<S>) -> [f64; K],
) {
    let with = |step: f64| {
        SimulationSettings::new(duration, step)
            .unwrap()
            .with_vaccination_schedule(schedule.clone())
            .unwrap()
    };
    let describe = || {
        format!(
            "{} {parameters:?} {initial:?} {schedule:?} duration {duration}",
            VACCINE_MODELS[index]
        )
    };
    let run = match simulate(parameters, initial, with(1.0)) {
        Ok(run) => run,
        Err(SimulationError::TimeStepTooLarge { .. }) => return,
        Err(error) => {
            evidence.failed[index] += 1;
            if evidence.lines.len() < KEPT_LINES {
                evidence
                    .lines
                    .push(format!("failed {error:?}: {}", describe()));
            }
            return;
        }
    };
    let Ok(reference) = simulate(parameters, initial, with(1.0 / 64.0)) else {
        return;
    };
    evidence.accepted[index] += 1;
    let local = |state, start: f64, step: f64| {
        let rate = VaccinationSchedule::new(&[(0.0, schedule.rate_at(start))]).unwrap();
        simulate(
            parameters,
            state,
            SimulationSettings::new(step, step / 64.0)
                .unwrap()
                .with_vaccination_schedule(rate)
                .unwrap(),
        )
        .map(|result| result.trajectory)
    };
    if scheduled_run_flagged(
        &run.trajectory,
        reference.trajectory.last().unwrap(),
        entries,
        local,
    ) {
        evidence.flagged[index] += 1;
        if evidence.lines.len() < KEPT_LINES {
            evidence.lines.push(format!("flagged: {}", describe()));
        }
    }
}

/// One adaptive row: the run at the default tolerances with daily records,
/// against RK4 at 1/64 day, or, with a forcing, against the same run at
/// rtol 1e-12. Flagged per `check_adaptive_run`; any error counts as failed.
#[allow(clippy::too_many_arguments)]
fn vaccine_adaptive_row<P: Copy + std::fmt::Debug, S: Copy + std::fmt::Debug, const K: usize>(
    evidence: &mut VaccineEvidence,
    index: usize,
    simulate: fn(P, S, SimulationSettings) -> Result<SimulationResult<S>, SimulationError>,
    parameters: P,
    initial: S,
    changes: &[(f64, f64)],
    forcing: Option<SeasonalForcing>,
    duration: f64,
    entries: fn(&Observation<S>) -> [f64; K],
) {
    // As in `gather_adaptive`, the change days move half a day later so that
    // the solver must stop between two records.
    let changes: Vec<(f64, f64)> = changes
        .iter()
        .map(|&(day, rate)| (day + 0.5, rate))
        .collect();
    let schedule = VaccinationSchedule::new(&changes).unwrap();
    let attach = |settings: SimulationSettings, forcing: Option<SeasonalForcing>| {
        let settings = settings
            .with_vaccination_schedule(schedule.clone())
            .unwrap();
        match forcing {
            Some(forcing) => settings.with_seasonal_forcing(forcing).unwrap(),
            None => settings,
        }
    };
    let describe = || {
        format!(
            "{} {parameters:?} {initial:?} {changes:?} {forcing:?} duration {duration}",
            VACCINE_MODELS[index]
        )
    };
    let reference = match forcing {
        Some(_) => attach(forcing_reference(duration, 1.0), forcing),
        None => SimulationSettings::new(duration, 1.0 / 64.0)
            .unwrap()
            .with_record_every(64)
            .unwrap()
            .with_vaccination_schedule(schedule.clone())
            .unwrap(),
    };
    let Ok(fine) = simulate(parameters, initial, reference) else {
        return;
    };
    let run = match simulate(
        parameters,
        initial,
        attach(
            SimulationSettings::adaptive(duration, 1.0).unwrap(),
            forcing,
        ),
    ) {
        Ok(run) => run,
        Err(error) => {
            evidence.failed[index] += 1;
            if evidence.lines.len() < KEPT_LINES {
                evidence
                    .lines
                    .push(format!("failed {error:?}: {}", describe()));
            }
            return;
        }
    };
    evidence.accepted[index] += 1;
    let local = |state, start: f64, interval: f64| {
        let rate = VaccinationSchedule::new(&[(0.0, schedule.rate_at(start))]).unwrap();
        let settings = match forcing {
            Some(forcing) => forcing_reference(interval, interval / 64.0)
                .with_seasonal_forcing(
                    SeasonalForcing::new(
                        forcing.amplitude(),
                        forcing.period_days(),
                        forcing.peak_day() - start,
                    )
                    .unwrap(),
                )
                .unwrap(),
            None => SimulationSettings::new(interval, interval / 64.0).unwrap(),
        };
        simulate(
            parameters,
            state,
            settings.with_vaccination_schedule(rate).unwrap(),
        )
        .map(|result| result.trajectory)
    };
    let change_days: Vec<f64> = changes.iter().map(|&(day, _)| day).collect();
    let check = check_adaptive_run(
        &run.trajectory,
        &fine.trajectory,
        &change_days,
        entries,
        local,
    );
    evidence.largest_difference[index] =
        evidence.largest_difference[index].max(check.largest_difference);
    if check.flagged {
        evidence.flagged[index] += 1;
        if evidence.lines.len() < KEPT_LINES {
            evidence.lines.push(format!(
                "flagged, largest difference {:.3e} N: {}",
                check.largest_difference,
                describe()
            ));
        }
    }
}

/// Which table `gather_vaccine_models` fills.
#[derive(Clone, Copy, PartialEq)]
enum VaccineTable {
    Fixed,
    FixedWithBirths,
    Adaptive,
    AdaptiveForced,
}

/// The evidence for the vaccine models (plan 034; design study
/// `design/030-vaccination-detail.md`, Q7). The draws are `draw_vaccinated`'s
/// (generators 42, 7 and 13: rates, durations, initial states, `omega`, two
/// vaccination changes with rates in `[0, 2)`), plus from generator 29, in
/// this order, an efficacy in `[0, 1)`, a vaccine waning rate (0 for half
/// the draws, else in `[0, 2.1)`) and an initial vaccinated share in
/// `[0, 0.2)`, which joins the initial-state weights. With births, `mu`
/// comes from `draw_mu` with generator 17, and for half the draws a
/// vaccination-at-birth coverage in `[0, 1)` from generator 37 (0 for the
/// rest). With seasonal forcing, from
/// generator 19 as in `gather_forced`. SIRV, SEIRV and SIRSV use these
/// `configurations` draws; SEIRSV sums the most rates, so few of them are
/// accepted at a one-day step, and it gets `seirsv_configurations` draws of
/// its own from generators 101, 103, 107 and 31 (adaptive runs are never
/// rejected, so the adaptive tables give it the shared draws).
fn gather_vaccine_models(
    configurations: u32,
    seirsv_configurations: u32,
    table: VaccineTable,
) -> VaccineEvidence {
    let mut evidence = VaccineEvidence::default();
    let fixed = matches!(table, VaccineTable::Fixed | VaccineTable::FixedWithBirths);
    let passes: Vec<(u32, [u64; 4], Vec<usize>)> = if fixed {
        vec![
            (configurations, [42, 7, 13, 29], vec![0, 1, 2]),
            (seirsv_configurations, [101, 103, 107, 31], vec![3]),
        ]
    } else {
        vec![(configurations, [42, 7, 13, 29], vec![0, 1, 2, 3])]
    };
    for (draws, seeds, models) in passes {
        let mut generator = Generator(seeds[0]);
        let mut omega_generator = Generator(seeds[1]);
        let mut schedule_generator = Generator(seeds[2]);
        let mut vaccine_generator = Generator(seeds[3]);
        let mut mu_generator = Generator(17);
        let mut forcing_generator = Generator(19);
        let mut coverage_generator = Generator(37);
        for _ in 0..draws {
            let draw = draw_vaccinated(
                &mut generator,
                &mut omega_generator,
                &mut schedule_generator,
            );
            let efficacy = vaccine_generator.unit();
            let waning = if vaccine_generator.unit() < 0.5 {
                0.0
            } else {
                vaccine_generator.unit() * 2.1
            };
            let share = vaccine_generator.unit() * 0.2;
            let mu = if table == VaccineTable::FixedWithBirths {
                draw_mu(&mut mu_generator)
            } else {
                0.0
            };
            // With births, half the draws vaccinate a fraction of them (plan 035).
            let coverage =
                if table == VaccineTable::FixedWithBirths && coverage_generator.unit() >= 0.5 {
                    coverage_generator.unit()
                } else {
                    0.0
                };
            let forcing = (table == VaccineTable::AdaptiveForced).then(|| {
                let amplitude = forcing_generator.unit();
                let period_days = 2.0 + forcing_generator.unit() * 398.0;
                let peak_day = forcing_generator.unit() * period_days;
                SeasonalForcing::new(amplitude, period_days, peak_day).unwrap()
            });
            // The initial states of `draw_vaccinated`, with a vaccinated
            // share added to the weights.
            let sir0 = draw.sir0;
            let sir_total = sir0.susceptible + sir0.infected + sir0.recovered;
            let scale = POPULATION / (sir_total + share * POPULATION);
            let sirv0 = SirvState {
                susceptible: sir0.susceptible * scale,
                infected: sir0.infected * scale,
                recovered: sir0.recovered * scale,
                vaccinated: share * POPULATION * scale,
            };
            let seir0 = draw.seir0;
            let seir_total = seir0.susceptible + seir0.exposed + seir0.infected + seir0.recovered;
            let scale = POPULATION / (seir_total + share * POPULATION);
            let seirv0 = SeirvState {
                susceptible: seir0.susceptible * scale,
                exposed: seir0.exposed * scale,
                infected: seir0.infected * scale,
                recovered: seir0.recovered * scale,
                vaccinated: share * POPULATION * scale,
            };
            let (beta, sigma, gamma, omega) = (draw.beta, draw.sigma, draw.gamma, draw.omega);
            let e = &mut evidence;
            for &model in &models {
                macro_rules! row {
                    ($simulate:ident, $parameters:expr, $initial:expr, $entries:expr) => {
                        if fixed {
                            vaccine_row(
                                e,
                                model,
                                $simulate,
                                $parameters,
                                $initial,
                                &draw.schedule,
                                draw.duration,
                                $entries,
                            )
                        } else {
                            vaccine_adaptive_row(
                                e,
                                model,
                                $simulate,
                                $parameters,
                                $initial,
                                &draw.changes,
                                forcing,
                                draw.duration,
                                $entries,
                            )
                        }
                    };
                }
                match model {
                    0 => row!(
                        simulate_sirv,
                        SirvParameters {
                            beta_per_day: beta,
                            gamma_per_day: gamma,
                            mu_per_day: mu,
                            vaccine_efficacy: efficacy,
                            vaccine_waning_per_day: waning,
                            birth_vaccination_coverage: coverage,
                        },
                        sirv0,
                        sirv_entries
                    ),
                    1 => row!(
                        simulate_seirv,
                        SeirvParameters {
                            beta_per_day: beta,
                            sigma_per_day: sigma,
                            gamma_per_day: gamma,
                            mu_per_day: mu,
                            vaccine_efficacy: efficacy,
                            vaccine_waning_per_day: waning,
                            birth_vaccination_coverage: coverage,
                        },
                        seirv0,
                        seirv_entries
                    ),
                    2 => row!(
                        simulate_sirsv,
                        SirsvParameters {
                            beta_per_day: beta,
                            gamma_per_day: gamma,
                            omega_per_day: omega,
                            mu_per_day: mu,
                            vaccine_efficacy: efficacy,
                            vaccine_waning_per_day: waning,
                            birth_vaccination_coverage: coverage,
                        },
                        sirv0,
                        sirv_entries
                    ),
                    _ => row!(
                        simulate_seirsv,
                        SeirsvParameters {
                            beta_per_day: beta,
                            sigma_per_day: sigma,
                            gamma_per_day: gamma,
                            omega_per_day: omega,
                            mu_per_day: mu,
                            vaccine_efficacy: efficacy,
                            vaccine_waning_per_day: waning,
                            birth_vaccination_coverage: coverage,
                        },
                        seirv0,
                        seirv_entries
                    ),
                }
            }
        }
    }
    evidence
}

fn report_vaccine(label: &str, evidence: &VaccineEvidence, adaptive: bool) {
    for model in 0..4 {
        println!(
            "{label}: {} accepted {}, flagged {}, failed {}{}",
            VACCINE_MODELS[model],
            evidence.accepted[model],
            evidence.flagged[model],
            evidence.failed[model],
            if adaptive {
                format!(
                    ", largest difference {:.1e} N",
                    evidence.largest_difference[model]
                )
            } else {
                String::new()
            }
        );
    }
    for line in &evidence.lines {
        println!("  {line}");
    }
    assert!(
        evidence.flagged.iter().all(|&count| count == 0),
        "{:#?}",
        evidence.lines
    );
    if adaptive {
        assert!(
            evidence.failed.iter().all(|&count| count == 0),
            "{:#?}",
            evidence.lines
        );
    }
    assert!(
        evidence.accepted.iter().all(|&count| count >= 3_000),
        "{:?}",
        evidence.accepted
    );
}

fn evidence_draws(default: u32, variable: &str) -> u32 {
    std::env::var(variable).map_or(default, |n| n.parse().unwrap())
}

#[test]
#[ignore = "minutes in release mode; run with --release -- --ignored --nocapture"]
fn stability_evidence_with_vaccine_models() {
    let (draws, seirsv) = (
        evidence_draws(250_000, "EVIDENCE_DRAWS"),
        evidence_draws(2_000_000, "EVIDENCE_SEIRSV_DRAWS"),
    );
    let evidence = gather_vaccine_models(draws, seirsv, VaccineTable::Fixed);
    report_vaccine("vaccine models, fixed step", &evidence, false);
    // Half the births draws have a large `mu`, which the limit rejects at a
    // one-day step, so this table takes twice as many draws.
    let evidence = gather_vaccine_models(2 * draws, 2 * seirsv, VaccineTable::FixedWithBirths);
    report_vaccine(
        "vaccine models, fixed step, births and deaths",
        &evidence,
        false,
    );
}

#[test]
#[ignore = "minutes in release mode; run with --release -- --ignored --nocapture"]
fn adaptive_evidence_with_vaccine_models() {
    let draws = evidence_draws(250_000, "EVIDENCE_DRAWS");
    let evidence = gather_vaccine_models(draws, 0, VaccineTable::Adaptive);
    report_vaccine("vaccine models, adaptive", &evidence, true);
    let evidence = gather_vaccine_models(draws, 0, VaccineTable::AdaptiveForced);
    report_vaccine(
        "vaccine models, adaptive, seasonal forcing",
        &evidence,
        true,
    );
}

/// SIR compartments and both counts.
fn sir_dose_entries(observation: &Observation<SirState>) -> [f64; 5] {
    let state = observation.state;
    [
        state.susceptible,
        state.infected,
        state.recovered,
        observation.cumulative_infections,
        observation.cumulative_vaccinations,
    ]
}

/// SEIR compartments and both counts.
fn seir_dose_entries(observation: &Observation<SeirState>) -> [f64; 6] {
    let state = observation.state;
    [
        state.susceptible,
        state.exposed,
        state.infected,
        state.recovered,
        observation.cumulative_infections,
        observation.cumulative_vaccinations,
    ]
}

const DOSE_MODELS: [&str; 8] = [
    "SIR", "SEIR", "SIRS", "SEIRS", "SIRV", "SEIRV", "SIRSV", "SEIRSV",
];

#[derive(Debug, Default)]
struct DoseEvidence {
    accepted: [u32; 8],
    flagged: [u32; 8],
    failed: [u32; 8],
    /// Accepted runs in which a campaign ran out of susceptibles.
    depleted: [u32; 8],
    lines: Vec<String>,
}

/// The doses in force over each recorded interval of `run`, as the run
/// applied them: 0 once its campaign has stopped (the vaccinations stop
/// growing), and whether the campaign ran out inside the interval (they
/// grow, but by less than the doses would give). `vaccinations` reads the
/// cumulative vaccinations of an observation.
fn dose_intervals<S>(run: &[Observation<S>], schedule: &DoseSchedule) -> Vec<(f64, bool)> {
    run.windows(2)
        .map(|pair| {
            let (start, end) = (pair[0].time_days, pair[1].time_days);
            let given = pair[1].cumulative_vaccinations - pair[0].cumulative_vaccinations;
            let scheduled = schedule.doses_at(start);
            if scheduled == 0.0 || given <= 0.0 {
                (0.0, false)
            } else {
                // The schedule is constant over a recorded interval of the
                // fixed-step runs; a full interval of doses means no event.
                let full = scheduled * (end - start);
                (scheduled, given < full * (1.0 - 1e-9))
            }
        })
        .collect()
}

/// One dose row, fixed step (1 day against 1/64 day, compared at the end) or
/// adaptive (default tolerances, daily records, against RK4 at 1/64 day,
/// compared at every record).
/// The direction rule compares each recorded interval with the exact flow
/// from the same state under the doses the run applied there (64
/// substeps); an interval in which a campaign ran out is skipped by it, as
/// intervals with a schedule change are, and the comparison with the fine
/// run covers it.
#[allow(clippy::too_many_arguments)]
fn dose_row<P: Copy + std::fmt::Debug, S: Copy + std::fmt::Debug, const K: usize>(
    evidence: &mut DoseEvidence,
    index: usize,
    adaptive: bool,
    simulate: fn(P, S, SimulationSettings) -> Result<SimulationResult<S>, SimulationError>,
    parameters: P,
    initial: S,
    schedule: &DoseSchedule,
    duration: f64,
    entries: fn(&Observation<S>) -> [f64; K],
) {
    let describe = || {
        format!(
            "{} {parameters:?} {initial:?} {schedule:?} duration {duration}",
            DOSE_MODELS[index]
        )
    };
    let settings = if adaptive {
        SimulationSettings::adaptive(duration, 1.0).unwrap()
    } else {
        SimulationSettings::new(duration, 1.0).unwrap()
    };
    let run = match simulate(
        parameters,
        initial,
        settings.with_dose_schedule(schedule.clone()).unwrap(),
    ) {
        Ok(run) => run,
        Err(SimulationError::TimeStepTooLarge { .. }) => return,
        Err(error) => {
            evidence.failed[index] += 1;
            if evidence.lines.len() < KEPT_LINES {
                evidence
                    .lines
                    .push(format!("failed {error:?}: {}", describe()));
            }
            return;
        }
    };
    let fine = SimulationSettings::new(duration, 1.0 / 64.0)
        .unwrap()
        .with_record_every(64)
        .unwrap()
        .with_dose_schedule(schedule.clone())
        .unwrap();
    let Ok(fine) = simulate(parameters, initial, fine) else {
        return;
    };
    evidence.accepted[index] += 1;
    if run.diagnostics.vaccination_depletions > 0 {
        evidence.depleted[index] += 1;
    }
    let intervals = dose_intervals(&run.trajectory, schedule);
    let wrong_direction =
        run.trajectory
            .windows(2)
            .zip(&intervals)
            .any(|(pair, &(doses, depletes))| {
                if depletes {
                    return false;
                }
                let (start, end) = (pair[0].time_days, pair[1].time_days);
                let mut local = SimulationSettings::new(end - start, (end - start) / 64.0).unwrap();
                if doses > 0.0 {
                    local = local
                        .with_dose_schedule(DoseSchedule::new(&[(0.0, doses)]).unwrap())
                        .unwrap();
                }
                let Ok(exact) = simulate(parameters, pair[0].state, local) else {
                    return false;
                };
                // The exact run counts from 0; shift its counts to the start.
                let offset = entries(&pair[0]);
                let exact: Vec<[f64; K]> = exact
                    .trajectory
                    .iter()
                    .map(|o| {
                        let mut values = entries(o);
                        values[K - 2] += offset[K - 2];
                        values[K - 1] += offset[K - 1];
                        values
                    })
                    .collect();
                against_exact_flow(entries(&pair[0]), entries(&pair[1]), &exact)
            });
    // As the other evidence: a fixed-step run is compared with the fine run
    // at its end (`scheduled_run_flagged`), an adaptive one at every record
    // (`check_adaptive_run`).
    let compared: Vec<(&Observation<S>, &Observation<S>)> = if adaptive {
        run.trajectory.iter().zip(&fine.trajectory).collect()
    } else {
        vec![(
            run.trajectory.last().unwrap(),
            fine.trajectory.last().unwrap(),
        )]
    };
    let largest_difference = compared
        .into_iter()
        .flat_map(|(a, b)| {
            let (a, b) = (entries(a), entries(b));
            (0..K).map(move |k| (a[k] - b[k]).abs() / POPULATION)
        })
        .fold(0.0, f64::max);
    if wrong_direction || largest_difference > MAX_INCIDENCE_ERROR {
        evidence.flagged[index] += 1;
        if evidence.lines.len() < KEPT_LINES {
            evidence.lines.push(format!(
                "flagged (wrong direction {wrong_direction}, difference {largest_difference:.3e} N): {}",
                describe()
            ));
        }
    }
}

/// The evidence for dose campaigns (plan 036). The draws are
/// `draw_vaccinated`'s (generators 42, 7 and 13), whose two schedule changes
/// become dose changes of `50 * value` doses a day (0 to 100 on a population
/// of 1,000), so that most campaigns run out within the run. The vaccine
/// models draw their efficacy and vaccine waning from generator 29 as in
/// `gather_vaccine_models`, and start with nobody vaccinated. SIR, SEIR,
/// SIRS and the vaccine models use `configurations` draws; SEIRS and SEIRSV,
/// whose limits sum the most rates, get `seirs_configurations` draws of
/// their own from generators 101, 103, 107 and 31 at a fixed step.
fn gather_doses(configurations: u32, seirs_configurations: u32, adaptive: bool) -> DoseEvidence {
    let mut evidence = DoseEvidence::default();
    let passes: Vec<(u32, [u64; 4], Vec<usize>)> = if adaptive {
        vec![(configurations, [42, 7, 13, 29], (0..8).collect())]
    } else {
        vec![
            (configurations, [42, 7, 13, 29], vec![0, 1, 2, 4, 5, 6]),
            (seirs_configurations, [101, 103, 107, 31], vec![3, 7]),
        ]
    };
    for (draws, seeds, models) in passes {
        let mut generator = Generator(seeds[0]);
        let mut omega_generator = Generator(seeds[1]);
        let mut schedule_generator = Generator(seeds[2]);
        let mut vaccine_generator = Generator(seeds[3]);
        for _ in 0..draws {
            let draw = draw_vaccinated(
                &mut generator,
                &mut omega_generator,
                &mut schedule_generator,
            );
            let efficacy = vaccine_generator.unit();
            let waning = if vaccine_generator.unit() < 0.5 {
                0.0
            } else {
                vaccine_generator.unit() * 2.1
            };
            let changes = draw.changes.map(|(day, value)| (day, 50.0 * value));
            let schedule = DoseSchedule::new(&changes).unwrap();
            let (beta, sigma, gamma, omega) = (draw.beta, draw.sigma, draw.gamma, draw.omega);
            let (sir0, seir0) = (draw.sir0, draw.seir0);
            let sirv0 = SirvState {
                susceptible: sir0.susceptible,
                infected: sir0.infected,
                recovered: sir0.recovered,
                vaccinated: 0.0,
            };
            let seirv0 = SeirvState {
                susceptible: seir0.susceptible,
                exposed: seir0.exposed,
                infected: seir0.infected,
                recovered: seir0.recovered,
                vaccinated: 0.0,
            };
            let (e, d) = (&mut evidence, draw.duration);
            for &model in &models {
                match model {
                    0 => dose_row(
                        e,
                        0,
                        adaptive,
                        simulate_sir,
                        SirParameters {
                            beta_per_day: beta,
                            gamma_per_day: gamma,
                            mu_per_day: 0.0,
                        },
                        sir0,
                        &schedule,
                        d,
                        sir_dose_entries,
                    ),
                    1 => dose_row(
                        e,
                        1,
                        adaptive,
                        simulate_seir,
                        SeirParameters {
                            beta_per_day: beta,
                            sigma_per_day: sigma,
                            gamma_per_day: gamma,
                            mu_per_day: 0.0,
                        },
                        seir0,
                        &schedule,
                        d,
                        seir_dose_entries,
                    ),
                    2 => dose_row(
                        e,
                        2,
                        adaptive,
                        simulate_sirs,
                        SirsParameters {
                            beta_per_day: beta,
                            gamma_per_day: gamma,
                            omega_per_day: omega,
                            mu_per_day: 0.0,
                        },
                        sir0,
                        &schedule,
                        d,
                        sir_dose_entries,
                    ),
                    3 => dose_row(
                        e,
                        3,
                        adaptive,
                        simulate_seirs,
                        SeirsParameters {
                            beta_per_day: beta,
                            sigma_per_day: sigma,
                            gamma_per_day: gamma,
                            omega_per_day: omega,
                            mu_per_day: 0.0,
                        },
                        seir0,
                        &schedule,
                        d,
                        seir_dose_entries,
                    ),
                    4 => dose_row(
                        e,
                        4,
                        adaptive,
                        simulate_sirv,
                        SirvParameters {
                            beta_per_day: beta,
                            gamma_per_day: gamma,
                            mu_per_day: 0.0,
                            vaccine_efficacy: efficacy,
                            vaccine_waning_per_day: waning,
                            birth_vaccination_coverage: 0.0,
                        },
                        sirv0,
                        &schedule,
                        d,
                        sirv_entries,
                    ),
                    5 => dose_row(
                        e,
                        5,
                        adaptive,
                        simulate_seirv,
                        SeirvParameters {
                            beta_per_day: beta,
                            sigma_per_day: sigma,
                            gamma_per_day: gamma,
                            mu_per_day: 0.0,
                            vaccine_efficacy: efficacy,
                            vaccine_waning_per_day: waning,
                            birth_vaccination_coverage: 0.0,
                        },
                        seirv0,
                        &schedule,
                        d,
                        seirv_entries,
                    ),
                    6 => dose_row(
                        e,
                        6,
                        adaptive,
                        simulate_sirsv,
                        SirsvParameters {
                            beta_per_day: beta,
                            gamma_per_day: gamma,
                            omega_per_day: omega,
                            mu_per_day: 0.0,
                            vaccine_efficacy: efficacy,
                            vaccine_waning_per_day: waning,
                            birth_vaccination_coverage: 0.0,
                        },
                        sirv0,
                        &schedule,
                        d,
                        sirv_entries,
                    ),
                    _ => dose_row(
                        e,
                        7,
                        adaptive,
                        simulate_seirsv,
                        SeirsvParameters {
                            beta_per_day: beta,
                            sigma_per_day: sigma,
                            gamma_per_day: gamma,
                            omega_per_day: omega,
                            mu_per_day: 0.0,
                            vaccine_efficacy: efficacy,
                            vaccine_waning_per_day: waning,
                            birth_vaccination_coverage: 0.0,
                        },
                        seirv0,
                        &schedule,
                        d,
                        seirv_entries,
                    ),
                }
            }
        }
    }
    evidence
}

fn report_doses(label: &str, evidence: &DoseEvidence, adaptive: bool) {
    for model in 0..8 {
        println!(
            "{label}: {} accepted {}, flagged {}, failed {}, ran out {}",
            DOSE_MODELS[model],
            evidence.accepted[model],
            evidence.flagged[model],
            evidence.failed[model],
            evidence.depleted[model]
        );
    }
    for line in &evidence.lines {
        println!("  {line}");
    }
    assert!(
        evidence.flagged.iter().all(|&count| count == 0),
        "{:#?}",
        evidence.lines
    );
    if adaptive {
        assert!(
            evidence.failed.iter().all(|&count| count == 0),
            "{:#?}",
            evidence.lines
        );
    }
    // Enough runs, and enough of them run out, that a pass tests the event.
    for model in 0..8 {
        assert!(evidence.accepted[model] >= 3_000, "{:?}", evidence.accepted);
        assert!(
            4 * evidence.depleted[model] >= evidence.accepted[model],
            "{:?} of {:?} ran out",
            evidence.depleted,
            evidence.accepted
        );
    }
}

#[test]
#[ignore = "minutes in release mode; run with --release -- --ignored --nocapture"]
fn stability_evidence_with_doses() {
    let evidence = gather_doses(
        evidence_draws(250_000, "EVIDENCE_DRAWS"),
        evidence_draws(2_000_000, "EVIDENCE_SEIRSV_DRAWS"),
        false,
    );
    report_doses("doses, fixed step", &evidence, false);
}

#[test]
#[ignore = "minutes in release mode; run with --release -- --ignored --nocapture"]
fn adaptive_evidence_with_doses() {
    let evidence = gather_doses(evidence_draws(250_000, "EVIDENCE_DRAWS"), 0, true);
    report_doses("doses, adaptive", &evidence, true);
}
