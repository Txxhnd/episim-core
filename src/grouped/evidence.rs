//! Tests and evidence for the grouped adaptive solver (plan 038).
//!
//! The evidence is two ignored tests, a gate for the public grouped models:
//!
//! ```sh
//! cargo test --release --lib grouped_evidence -- --ignored --nocapture
//! ```
//!
//! Each draws 250,000 grouped configurations as the design study did
//! (`design/028-group-structure.md`, Q6), runs them adaptively at the
//! default tolerances with one record a day, and compares them with a
//! fixed-step RK4 reference at 1/64 day on slices (below, test-only). A run
//! is flagged if an entry moves against the exact flow over a recorded day
//! (the reference over that day, 64 substeps, from the recorded state), or
//! a recorded entry of group `i` misses the reference by more than
//! `0.1 N_i`. Every run must complete: an error is a failure.

use super::adaptive::{GroupedOutput, check_groups};
use super::{GroupedDerivative, GroupedRates, run_grouped};
use crate::contacts::{ContactMatrix, largest_row_sum};
use crate::error::SimulationError;
use crate::result::SimulationDiagnostics;
use crate::settings::SimulationSettings;
use crate::{SeirParameters, SeirState, SirParameters, SirState, simulate_seir, simulate_sir};

const SIR_NAMES: &[&str] = &["susceptible", "infected", "recovered"];
const SEIR_NAMES: &[&str] = &["susceptible", "exposed", "infected", "recovered"];

fn names(rates: &GroupedRates) -> &'static [&'static str] {
    if rates.sigma.is_some() {
        SEIR_NAMES
    } else {
        SIR_NAMES
    }
}

/// A fixed-step RK4 run on slices with the grouped derivative, recording
/// every `record_every` steps: the reference of the evidence. No stability
/// limit is applied. The arithmetic of each step is that of `rk4_step`.
fn rk4_reference(
    rates: GroupedRates,
    contacts: &ContactMatrix,
    compartments: &[f64],
    duration: f64,
    step: f64,
    record_every: usize,
) -> Result<GroupedOutput, SimulationError> {
    let g = contacts.groups();
    let k = rates.compartments();
    let populations: Vec<f64> = (0..g)
        .map(|i| (0..k).map(|c| compartments[c * g + i]).sum())
        .collect();
    let derivative = GroupedDerivative::new(rates, contacts, &populations);
    let length = (k + 2) * g;
    let mut state = compartments.to_vec();
    state.resize(length, 0.0);
    let mut k1 = vec![0.0; length];
    let mut k2 = vec![0.0; length];
    let mut k3 = vec![0.0; length];
    let mut k4 = vec![0.0; length];
    let mut stage = vec![0.0; length];
    let mut diagnostics = SimulationDiagnostics {
        steps_executed: 0,
        rejected_steps: 0,
        maximum_absolute_population_drift: 0.0,
        maximum_relative_population_drift: 0.0,
        tolerated_negative_value_count: 0,
        vaccination_depletions: 0,
        first_vaccination_depletion_day: None,
    };
    let steps = (duration / step * (1.0 - 4.0 * f64::EPSILON))
        .ceil()
        .max(1.0) as usize;
    let mut output = GroupedOutput {
        times: vec![0.0],
        states: vec![state.clone()],
        diagnostics,
    };
    let mut time = 0.0;
    for index in 1..=steps {
        let h = step.min(duration - time);
        let f =
            |values: &[f64], slope: &mut [f64]| derivative.evaluate(rates.beta, 0.0, values, slope);
        f(&state, &mut k1);
        for i in 0..length {
            stage[i] = state[i] + h / 2.0 * k1[i];
        }
        f(&stage, &mut k2);
        for i in 0..length {
            stage[i] = state[i] + h / 2.0 * k2[i];
        }
        f(&stage, &mut k3);
        for i in 0..length {
            stage[i] = state[i] + h * k3[i];
        }
        f(&stage, &mut k4);
        for i in 0..length {
            state[i] += h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
        }
        time = if index == steps {
            duration
        } else {
            index as f64 * step
        };
        check_groups(&state, k, names(&rates), &populations, &mut diagnostics)?;
        if index % record_every == 0 || index == steps {
            output.times.push(time);
            output.states.push(state.clone());
        }
    }
    output.diagnostics = diagnostics;
    Ok(output)
}

fn adaptive(duration: f64, tolerance: f64) -> SimulationSettings {
    SimulationSettings::adaptive(duration, 1.0)
        .unwrap()
        .with_tolerances(tolerance, 1e-15)
        .unwrap()
        .with_max_steps(10_000_000)
        .unwrap()
}

/// Largest difference over the compartments and cumulative infections of a
/// grouped run against scalar entries, record by record.
fn largest_difference(a: &[Vec<f64>], b: &[Vec<f64>], entries: usize) -> f64 {
    assert_eq!(a.len(), b.len());
    a.iter()
        .zip(b)
        .flat_map(|(x, y)| (0..entries).map(move |i| (x[i] - y[i]).abs()))
        .fold(0.0, f64::max)
}

#[test]
fn one_group_matches_the_scalar_adaptive_models() {
    let one = ContactMatrix::from_rows(&[vec![1.0]]).unwrap();
    let settings = adaptive(160.0, 1e-12);
    let grouped = run_grouped(
        GroupedRates {
            beta: 0.3,
            sigma: None,
            gamma: 0.1,
        },
        &one,
        &[990.0, 10.0, 0.0],
        SIR_NAMES,
        &settings,
    )
    .unwrap();
    let scalar = simulate_sir(
        SirParameters {
            beta_per_day: 0.3,
            gamma_per_day: 0.1,
            mu_per_day: 0.0,
        },
        SirState {
            susceptible: 990.0,
            infected: 10.0,
            recovered: 0.0,
        },
        settings.clone(),
    )
    .unwrap();
    let scalar: Vec<Vec<f64>> = scalar
        .trajectory
        .iter()
        .map(|o| {
            vec![
                o.state.susceptible,
                o.state.infected,
                o.state.recovered,
                o.cumulative_infections,
            ]
        })
        .collect();
    let difference = largest_difference(&grouped.states, &scalar, 4);
    assert!(difference < 1e-7, "SIR: {difference}");

    let grouped = run_grouped(
        GroupedRates {
            beta: 0.5,
            sigma: Some(0.2),
            gamma: 0.1,
        },
        &one,
        &[980.0, 10.0, 10.0, 0.0],
        SEIR_NAMES,
        &settings,
    )
    .unwrap();
    let scalar = simulate_seir(
        SeirParameters {
            beta_per_day: 0.5,
            sigma_per_day: 0.2,
            gamma_per_day: 0.1,
            mu_per_day: 0.0,
        },
        SeirState {
            susceptible: 980.0,
            exposed: 10.0,
            infected: 10.0,
            recovered: 0.0,
        },
        settings,
    )
    .unwrap();
    let scalar: Vec<Vec<f64>> = scalar
        .trajectory
        .iter()
        .map(|o| {
            vec![
                o.state.susceptible,
                o.state.exposed,
                o.state.infected,
                o.state.recovered,
                o.cumulative_infections,
            ]
        })
        .collect();
    let difference = largest_difference(&grouped.states, &scalar, 5);
    assert!(difference < 1e-7, "SEIR: {difference}");
}

#[test]
fn groups_that_do_not_mix_are_separate_scalar_runs() {
    let separate = ContactMatrix::from_rows(&[vec![1.0, 0.0], vec![0.0, 1.0]]).unwrap();
    let settings = adaptive(160.0, 1e-12);
    let rates = GroupedRates {
        beta: 0.3,
        sigma: None,
        gamma: 0.1,
    };
    let grouped = run_grouped(
        rates,
        &separate,
        &[990.0, 495.0, 10.0, 5.0, 0.0, 0.0],
        SIR_NAMES,
        &settings,
    )
    .unwrap();
    for (group, (s, i)) in [(990.0, 10.0), (495.0, 5.0)].into_iter().enumerate() {
        let scalar = simulate_sir(
            SirParameters {
                beta_per_day: 0.3,
                gamma_per_day: 0.1,
                mu_per_day: 0.0,
            },
            SirState {
                susceptible: s,
                infected: i,
                recovered: 0.0,
            },
            settings.clone(),
        )
        .unwrap();
        for (o, v) in scalar.trajectory.iter().zip(&grouped.states) {
            for (a, b) in [
                (o.state.susceptible, v[group]),
                (o.state.infected, v[2 + group]),
                (o.state.recovered, v[4 + group]),
                (o.cumulative_infections, v[6 + group]),
            ] {
                assert!((a - b).abs() < 1e-7, "group {group}: {a} against {b}");
            }
        }
    }
}

#[test]
fn proportionate_mixing_sums_to_the_scalar_model() {
    let sizes = [100.0, 300.0, 250.0, 350.0];
    let rows: Vec<Vec<f64>> = (0..4)
        .map(|_| sizes.iter().map(|n| n / 1000.0).collect())
        .collect();
    let mixing = ContactMatrix::from_rows(&rows).unwrap();
    let mut compartments = vec![0.0; 12];
    for i in 0..4 {
        compartments[i] = sizes[i] * 0.99;
        compartments[4 + i] = sizes[i] * 0.01;
    }
    // At a tight tolerance: the grouped and scalar solvers choose different
    // steps, and at the default tolerance each is accurate to about 5e-4
    // people only.
    let settings = adaptive(160.0, 1e-12);
    let grouped = run_grouped(
        GroupedRates {
            beta: 0.3,
            sigma: None,
            gamma: 0.1,
        },
        &mixing,
        &compartments,
        SIR_NAMES,
        &settings,
    )
    .unwrap();
    let scalar = simulate_sir(
        SirParameters {
            beta_per_day: 0.3,
            gamma_per_day: 0.1,
            mu_per_day: 0.0,
        },
        SirState {
            susceptible: 990.0,
            infected: 10.0,
            recovered: 0.0,
        },
        settings,
    )
    .unwrap();
    for (o, v) in scalar.trajectory.iter().zip(&grouped.states) {
        let sum = |c: usize| v[c * 4..(c + 1) * 4].iter().sum::<f64>();
        for (a, b) in [
            (o.state.susceptible, sum(0)),
            (o.state.infected, sum(1)),
            (o.state.recovered, sum(2)),
            (o.cumulative_infections, sum(3)),
        ] {
            assert!((a - b).abs() < 1e-6, "{a} against {b}");
        }
    }
}

#[test]
fn grouped_runs_check_every_group() {
    let mut diagnostics = SimulationDiagnostics {
        steps_executed: 0,
        rejected_steps: 0,
        maximum_absolute_population_drift: 0.0,
        maximum_relative_population_drift: 0.0,
        tolerated_negative_value_count: 0,
        vaccination_depletions: 0,
        first_vaccination_depletion_day: None,
    };
    // Group 2's infected are negative; group 1 is fine.
    let values = [90.0, 50.0, 10.0, -1.0, 0.0, 51.0, 0.0, 0.0, 0.0, 0.0];
    assert_eq!(
        check_groups(&values, 3, SIR_NAMES, &[100.0, 50.0], &mut diagnostics),
        Err(SimulationError::NegativeCompartment {
            compartment: "infected"
        })
    );
    // A group whose population drifts is rejected even if the total holds.
    let values = [90.0, 51.0, 10.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
    assert_eq!(
        check_groups(
            &values,
            3,
            SIR_NAMES,
            &[100.0, 51.0 - 1.0],
            &mut diagnostics
        ),
        Err(SimulationError::PopulationConservationViolation)
    );
    assert_eq!(
        run_grouped(
            GroupedRates {
                beta: 0.3,
                sigma: None,
                gamma: 0.1,
            },
            &ContactMatrix::from_rows(&[vec![1.0]]).unwrap(),
            &[990.0, 10.0, 0.0],
            SIR_NAMES,
            &SimulationSettings::new(10.0, 0.25).unwrap(),
        ),
        Err(SimulationError::GroupedModelNeedsAdaptiveStep)
    );
    assert_eq!(
        run_grouped(
            GroupedRates {
                beta: 0.3,
                sigma: None,
                gamma: 0.1,
            },
            &ContactMatrix::from_rows(&[vec![1.0]]).unwrap(),
            &[990.0, 10.0, 0.0],
            SIR_NAMES,
            &SimulationSettings::adaptive(10.0, 1.0)
                .unwrap()
                .with_dose_schedule(crate::DoseSchedule::new(&[(0.0, 5.0)]).unwrap())
                .unwrap(),
        ),
        Err(SimulationError::DoseScheduleNotSupported)
    );
}

/// The evidence tests' deterministic generator.
struct Generator(u64);

impl Generator {
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

#[derive(Debug, Default)]
struct Tally {
    completed: u32,
    flagged: u32,
    failed: u32,
    errors: std::collections::BTreeMap<String, u32>,
    largest_difference: f64,
    accepted_steps: u64,
    rejected_steps: u64,
    lines: Vec<String>,
}

/// Whether some entry moved from `before` to `after` against the exact flow,
/// over an interval on which that flow is monotone (as `against_exact_flow`
/// in `tests/stability_evidence_tests.rs`).
fn against_exact_flow(before: &[f64], after: &[f64], exact: &[Vec<f64>], tolerance: f64) -> bool {
    (0..before.len()).any(|entry| {
        let rising = exact.windows(2).all(|pair| pair[1][entry] > pair[0][entry]);
        let falling = exact.windows(2).all(|pair| pair[1][entry] < pair[0][entry]);
        let change = after[entry] - before[entry];
        (rising && change < -tolerance) || (falling && change > tolerance)
    })
}

/// The study's draws: 2 to 8 groups, rates as in `gather`, group sizes in
/// `[50, 1050)`, a reciprocal `C` (`C[i][j] = M[i][j] / N_i`, `M` symmetric,
/// 30% of the off-diagonal pairs not mixing) scaled so that its largest row
/// sum lies in `[0.25, 2)`, and random initial fractions per group.
fn gather(draws: u32, seir: bool) -> Tally {
    let mut generator = Generator(42);
    let mut sigma_generator = Generator(43);
    let mut tally = Tally::default();
    for _ in 0..draws {
        let groups = 2 + (generator.unit() * 7.0) as usize;
        let beta = generator.unit() * 2.1;
        let gamma = (generator.unit() * 2.1).max(1e-3);
        let mut duration = 2.0 + (generator.unit() * 40.0).floor();
        if generator.unit() < 0.3 {
            duration += generator.unit();
        }
        let sizes: Vec<f64> = (0..groups)
            .map(|_| 1000.0 * (0.05 + generator.unit()))
            .collect();
        let mut c = vec![0.0; groups * groups];
        for i in 0..groups {
            for j in i..groups {
                let m = if i != j && generator.unit() < 0.3 {
                    0.0
                } else {
                    generator.unit()
                };
                c[i * groups + j] = m / sizes[i];
                c[j * groups + i] = m / sizes[j];
            }
        }
        let scale = (0.25 + generator.unit() * 1.75) / largest_row_sum(&c, groups);
        let rows: Vec<Vec<f64>> = (0..groups)
            .map(|i| (0..groups).map(|j| c[i * groups + j] * scale).collect())
            .collect();
        let contacts = ContactMatrix::from_rows(&rows).unwrap();
        let sigma = (sigma_generator.unit() * 2.1).max(1e-3);
        let rates = GroupedRates {
            beta,
            sigma: seir.then_some(sigma),
            gamma,
        };
        let k = rates.compartments();
        let mut compartments = vec![0.0; k * groups];
        for i in 0..groups {
            let (a, b, r) = (generator.unit(), generator.unit(), generator.unit() * 0.2);
            let e = if seir { sigma_generator.unit() } else { 0.0 };
            let total = a + b + r + e;
            compartments[i] = sizes[i] * a / total;
            if seir {
                compartments[groups + i] = sizes[i] * e / total;
                compartments[2 * groups + i] = sizes[i] * b / total;
                compartments[3 * groups + i] = sizes[i] * r / total;
            } else {
                compartments[groups + i] = sizes[i] * b / total;
                compartments[2 * groups + i] = sizes[i] * r / total;
            }
        }
        let describe = || {
            format!(
                "groups {groups} {rates:?} C {rows:?} initial {compartments:?} duration {duration}"
            )
        };
        let Ok(fine) = rk4_reference(rates, &contacts, &compartments, duration, 1.0 / 64.0, 64)
        else {
            continue;
        };
        let run = match run_grouped(
            rates,
            &contacts,
            &compartments,
            names(&rates),
            &SimulationSettings::adaptive(duration, 1.0).unwrap(),
        ) {
            Ok(run) => run,
            Err(error) => {
                tally.failed += 1;
                *tally.errors.entry(format!("{error:?}")).or_default() += 1;
                if tally.lines.len() < 5 {
                    tally
                        .lines
                        .push(format!("failed {error:?}: {}", describe()));
                }
                continue;
            }
        };
        tally.completed += 1;
        tally.accepted_steps += run.diagnostics.steps_executed as u64;
        tally.rejected_steps += run.diagnostics.rejected_steps as u64;
        assert_eq!(run.times, fine.times);
        let entries = (k + 1) * groups;
        let mut largest = 0.0_f64;
        let mut wrong = false;
        for (a, b) in run.states.iter().zip(&fine.states) {
            for e in 0..entries {
                largest = largest.max((a[e] - b[e]).abs() / sizes[e % groups]);
            }
        }
        for (pair, times) in run.states.windows(2).zip(run.times.windows(2)) {
            let interval = times[1] - times[0];
            let start = &pair[0][..k * groups];
            let Ok(exact) = rk4_reference(rates, &contacts, start, interval, interval / 64.0, 1)
            else {
                continue;
            };
            let exact: Vec<Vec<f64>> = exact
                .states
                .iter()
                .map(|s| {
                    let mut s = s[..entries].to_vec();
                    for i in 0..groups {
                        s[k * groups + i] += pair[0][k * groups + i];
                    }
                    s
                })
                .collect();
            let total: f64 = sizes.iter().sum();
            if against_exact_flow(
                &pair[0][..entries],
                &pair[1][..entries],
                &exact,
                1e-9 * total,
            ) {
                wrong = true;
                break;
            }
        }
        tally.largest_difference = tally.largest_difference.max(largest);
        if wrong || largest > 0.1 {
            tally.flagged += 1;
            if tally.lines.len() < 5 {
                tally.lines.push(format!(
                    "flagged (wrong direction {wrong}, difference {largest:.3e} N_i): {}",
                    describe()
                ));
            }
        }
    }
    tally
}

fn report(label: &str, tally: &Tally) {
    println!(
        "grouped {label}: completed {}, flagged {}, failed {} {:?}, largest difference {:.1e} N_i, rejected / accepted steps {:.4}",
        tally.completed,
        tally.flagged,
        tally.failed,
        tally.errors,
        tally.largest_difference,
        tally.rejected_steps as f64 / tally.accepted_steps.max(1) as f64
    );
    for line in &tally.lines {
        println!("  {line}");
    }
    assert_eq!(tally.flagged, 0, "{:#?}", tally.lines);
    assert_eq!(tally.failed, 0, "{:#?}", tally.lines);
}

fn draws() -> u32 {
    std::env::var("EVIDENCE_DRAWS").map_or(250_000, |n| n.parse().unwrap())
}

#[test]
#[ignore = "minutes in release mode; run with --release --lib grouped_evidence -- --ignored"]
fn grouped_evidence_sir() {
    report("SIR", &gather(draws(), false));
}

#[test]
#[ignore = "minutes in release mode; run with --release --lib grouped_evidence -- --ignored"]
fn grouped_evidence_seir() {
    report("SEIR", &gather(draws(), true));
}
