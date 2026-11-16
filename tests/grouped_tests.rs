use episim_core::{
    ContactMatrix, GroupedSeirParameters, GroupedSeirState, GroupedSirParameters, GroupedSirState,
    SeirParameters, SeirState, SimulationError, SimulationSettings, SirParameters, SirState,
    VaccinationSchedule, estimate_grouped_sir_step_error, simulate_grouped_seir,
    simulate_grouped_sir, simulate_seir, simulate_sir,
};

fn tight(duration: f64) -> SimulationSettings {
    SimulationSettings::adaptive(duration, 1.0)
        .unwrap()
        .with_tolerances(1e-12, 1e-15)
        .unwrap()
        .with_max_steps(10_000_000)
        .unwrap()
}

fn contacts(rows: &[&[f64]]) -> ContactMatrix {
    ContactMatrix::from_rows(&rows.iter().map(|row| row.to_vec()).collect::<Vec<_>>()).unwrap()
}

fn sir(beta: f64, gamma: f64, matrix: ContactMatrix) -> GroupedSirParameters {
    GroupedSirParameters {
        beta_per_day: beta,
        gamma_per_day: gamma,
        contacts: matrix,
    }
}

#[test]
fn one_group_is_the_scalar_model() {
    let grouped = simulate_grouped_sir(
        &sir(0.3, 0.1, contacts(&[&[1.0]])),
        &GroupedSirState {
            susceptible: vec![990.0],
            infected: vec![10.0],
            recovered: vec![0.0],
        },
        tight(160.0),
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
        tight(160.0),
    )
    .unwrap();
    for (g, s) in grouped.trajectory.iter().zip(&scalar.trajectory) {
        for (a, b) in [
            (g.state.susceptible[0], s.state.susceptible),
            (g.state.infected[0], s.state.infected),
            (g.state.recovered[0], s.state.recovered),
            (g.total_cumulative_infections(), s.cumulative_infections),
        ] {
            assert!((a - b).abs() < 1e-7, "{a} against {b}");
        }
    }
    let (g, s) = (grouped.metrics, scalar.metrics);
    assert!((g.basic_reproduction_number - s.basic_reproduction_number).abs() < 1e-12);
    let (gf, sf) = (
        g.final_size_fraction.unwrap(),
        s.final_size_fraction.unwrap(),
    );
    assert!((gf - sf).abs() < 1e-12, "{gf} against {sf}");

    let grouped = simulate_grouped_seir(
        &GroupedSeirParameters {
            beta_per_day: 0.5,
            sigma_per_day: 0.2,
            gamma_per_day: 0.1,
            contacts: contacts(&[&[1.0]]),
        },
        &GroupedSeirState {
            susceptible: vec![980.0],
            exposed: vec![10.0],
            infected: vec![10.0],
            recovered: vec![0.0],
        },
        tight(160.0),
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
        tight(160.0),
    )
    .unwrap();
    for (g, s) in grouped.trajectory.iter().zip(&scalar.trajectory) {
        for (a, b) in [
            (g.state.susceptible[0], s.state.susceptible),
            (g.state.exposed[0], s.state.exposed),
            (g.state.infected[0], s.state.infected),
            (g.state.recovered[0], s.state.recovered),
        ] {
            assert!((a - b).abs() < 1e-7, "{a} against {b}");
        }
    }
    let (gf, sf) = (
        grouped.metrics.final_size_fraction.unwrap(),
        scalar.metrics.final_size_fraction.unwrap(),
    );
    assert!((gf - sf).abs() < 1e-12, "{gf} against {sf}");
}

#[test]
fn groups_that_do_not_mix_are_separate_runs() {
    let grouped = simulate_grouped_sir(
        &sir(0.3, 0.1, contacts(&[&[1.0, 0.0], &[0.0, 1.0]])),
        &GroupedSirState {
            susceptible: vec![990.0, 495.0],
            infected: vec![10.0, 5.0],
            recovered: vec![0.0, 0.0],
        },
        tight(160.0),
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
            tight(160.0),
        )
        .unwrap();
        for (g, o) in grouped.trajectory.iter().zip(&scalar.trajectory) {
            assert!((g.state.infected[group] - o.state.infected).abs() < 1e-7);
            assert!((g.cumulative_infections[group] - o.cumulative_infections).abs() < 1e-7);
        }
    }
}

#[test]
fn proportionate_mixing_sums_to_the_scalar_model() {
    let sizes = [100.0, 300.0, 250.0, 350.0];
    let row: Vec<f64> = sizes.iter().map(|n| n / 1000.0).collect();
    let matrix = ContactMatrix::from_rows(&vec![row; 4]).unwrap();
    let grouped = simulate_grouped_sir(
        &sir(0.3, 0.1, matrix),
        &GroupedSirState {
            susceptible: sizes.iter().map(|n| n * 0.99).collect(),
            infected: sizes.iter().map(|n| n * 0.01).collect(),
            recovered: vec![0.0; 4],
        },
        tight(160.0),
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
        tight(160.0),
    )
    .unwrap();
    for (g, s) in grouped.trajectory.iter().zip(&scalar.trajectory) {
        let infected: f64 = g.state.infected.iter().sum();
        assert!((infected - s.state.infected).abs() < 1e-6);
    }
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

#[test]
fn final_size_per_group_is_where_a_long_run_ends() {
    let mut generator = Generator(23);
    for groups in [2, 8] {
        let sizes: Vec<f64> = (0..groups)
            .map(|_| 1000.0 * (0.2 + generator.unit()))
            .collect();
        let mut rows = vec![vec![0.0; groups]; groups];
        for i in 0..groups {
            for j in i..groups {
                let m = generator.unit();
                rows[i][j] = m / sizes[i];
                rows[j][i] = m / sizes[j];
            }
        }
        let matrix = ContactMatrix::from_rows(&rows).unwrap();
        let rho = matrix.spectral_radius().unwrap();
        for r0 in [1.5, 3.0] {
            let gamma = 0.2;
            let mut infected = vec![0.0; groups];
            infected[0] = 1.0;
            let susceptible: Vec<f64> = (0..groups).map(|i| sizes[i] - infected[i]).collect();
            let run = simulate_grouped_sir(
                &sir(r0 * gamma / rho, gamma, matrix.clone()),
                &GroupedSirState {
                    susceptible: susceptible.clone(),
                    infected,
                    recovered: vec![0.0; groups],
                },
                SimulationSettings::adaptive(4000.0, 100.0)
                    .unwrap()
                    .with_tolerances(1e-10, 1e-15)
                    .unwrap(),
            )
            .unwrap();
            assert!((run.metrics.basic_reproduction_number - r0).abs() < 1e-9);
            let last = &run.trajectory.last().unwrap().state;
            for i in 0..groups {
                let z = (susceptible[i] - last.susceptible[i]) / sizes[i];
                let metric = run.group_metrics[i].final_size_fraction.unwrap();
                assert!(
                    (metric - z).abs() < 1e-6,
                    "{groups} groups, R0 {r0}, group {i}: {metric} against {z}"
                );
            }
        }
    }
}

#[test]
fn a_group_infection_cannot_reach_stays_untouched() {
    let run = simulate_grouped_sir(
        &sir(0.3, 0.1, contacts(&[&[1.0, 0.0], &[0.0, 1.0]])),
        &GroupedSirState {
            susceptible: vec![990.0, 500.0],
            infected: vec![10.0, 0.0],
            recovered: vec![0.0, 0.0],
        },
        SimulationSettings::adaptive(160.0, 1.0).unwrap(),
    )
    .unwrap();
    assert_eq!(run.group_metrics[1].final_size_fraction, Some(0.0));
    for observation in &run.trajectory {
        assert_eq!(observation.state.susceptible[1], 500.0);
        assert_eq!(observation.state.infected[1], 0.0);
    }
}

/// Row `i` is the person at risk: the matrix and its transpose describe
/// different populations, and give different epidemics.
#[test]
fn the_contact_matrix_has_an_orientation() {
    let initial = GroupedSirState {
        susceptible: vec![1_990.0, 8_000.0],
        infected: vec![10.0, 0.0],
        recovered: vec![0.0, 0.0],
    };
    // The adults' peak: they meet children at 0.125 in one matrix and at 0.5
    // in the other. (The children's peak, driven by their contacts with each
    // other, falls on the same recorded day in both.)
    let adults_peak = |matrix: ContactMatrix| {
        simulate_grouped_sir(
            &sir(0.2, 0.1, matrix),
            &initial,
            SimulationSettings::adaptive(365.0, 1.0).unwrap(),
        )
        .unwrap()
        .group_metrics[1]
            .peak_infectious
    };
    let as_given = adults_peak(contacts(&[&[2.0, 0.5], &[0.125, 1.0]]));
    let transposed = adults_peak(contacts(&[&[2.0, 0.125], &[0.5, 1.0]]));
    assert!(
        ((as_given - transposed) / as_given).abs() > 0.01,
        "{as_given} against {transposed}"
    );
}

#[test]
fn grouped_models_reject_invalid_inputs() {
    let state = GroupedSirState {
        susceptible: vec![990.0, 500.0],
        infected: vec![10.0, 0.0],
        recovered: vec![0.0, 0.0],
    };
    let parameters = sir(0.3, 0.1, contacts(&[&[1.0, 0.5], &[0.5, 1.0]]));
    let adaptive = SimulationSettings::adaptive(10.0, 1.0).unwrap();
    assert_eq!(
        simulate_grouped_sir(
            &parameters,
            &state,
            SimulationSettings::new(10.0, 0.25).unwrap()
        ),
        Err(SimulationError::GroupedModelNeedsAdaptiveStep)
    );
    let short = GroupedSirState {
        recovered: vec![0.0],
        ..state.clone()
    };
    assert_eq!(
        simulate_grouped_sir(&parameters, &short, adaptive.clone()),
        Err(SimulationError::GroupCountMismatch)
    );
    let empty = GroupedSirState {
        susceptible: vec![990.0, 0.0],
        ..state.clone()
    };
    assert_eq!(
        simulate_grouped_sir(&parameters, &empty, adaptive.clone()),
        Err(SimulationError::InvalidPopulation)
    );
    let negative = GroupedSirState {
        infected: vec![10.0, -1.0],
        ..state.clone()
    };
    assert_eq!(
        simulate_grouped_sir(&parameters, &negative, adaptive.clone()),
        Err(SimulationError::InvalidInitialState {
            compartment: "infected"
        })
    );
    assert_eq!(
        simulate_grouped_sir(
            &sir(0.3, 0.0, parameters.contacts.clone()),
            &state,
            adaptive.clone()
        ),
        Err(SimulationError::InvalidParameter {
            name: "gamma_per_day"
        })
    );
    // The design study's matrix whose spectral radius does not converge.
    let stubborn = ContactMatrix::from_rows(&[
        vec![
            0.786469769022849,
            0.5794073537722084,
            5.3215160711928e-10,
            7.593185890522323e-10,
        ],
        vec![
            0.26508783221390875,
            0.6730164446042189,
            4.321253269058745e-12,
            2.7873288730533632e-11,
        ],
        vec![
            3.397901174890905e-10,
            1.75985204102603e-10,
            0.926033941558006,
            0.22489026702341197,
        ],
        vec![
            1.4492790329014373e-10,
            5.643853824334488e-10,
            0.7389718445504663,
            0.29346613500646557,
        ],
    ])
    .unwrap();
    let four = GroupedSirState {
        susceptible: vec![100.0; 4],
        infected: vec![1.0, 0.0, 0.0, 0.0],
        recovered: vec![0.0; 4],
    };
    match simulate_grouped_sir(&sir(0.3, 0.1, stubborn), &four, adaptive) {
        Err(SimulationError::ReproductionNumberNotConverged { lower, upper }) => {
            assert!(lower <= upper, "[{lower}, {upper}]");
        }
        other => panic!("expected no convergence, got {other:?}"),
    }
}

#[test]
fn vaccination_reduces_every_groups_peak() {
    let parameters = sir(0.25, 0.1, contacts(&[&[2.0, 0.5], &[0.125, 1.0]]));
    let state = GroupedSirState {
        susceptible: vec![1_990.0, 8_000.0],
        infected: vec![10.0, 0.0],
        recovered: vec![0.0, 0.0],
    };
    let run =
        |settings: SimulationSettings| simulate_grouped_sir(&parameters, &state, settings).unwrap();
    let plain = run(SimulationSettings::adaptive(365.0, 1.0).unwrap());
    let vaccinated = run(SimulationSettings::adaptive(365.0, 1.0)
        .unwrap()
        .with_vaccination_schedule(VaccinationSchedule::new(&[(0.0, 0.02)]).unwrap())
        .unwrap());
    for group in 0..2 {
        assert!(
            vaccinated.group_metrics[group].peak_infectious
                < plain.group_metrics[group].peak_infectious
        );
    }
    assert!(vaccinated.metrics.cumulative_vaccinations > 0.0);
    assert_eq!(vaccinated.metrics.final_size_fraction, None);
    let estimate = estimate_grouped_sir_step_error(
        &parameters,
        &state,
        SimulationSettings::adaptive(365.0, 1.0).unwrap(),
    )
    .unwrap();
    assert!(estimate.max_absolute_error < 1.0, "{estimate:?}");
}
