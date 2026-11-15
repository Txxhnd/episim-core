use episim_core::{
    SeirParameters, SeirState, SeirsParameters, SimulationError, SimulationSettings, SirParameters,
    SirState, SirsParameters, SisParameters, SisState, VaccinationSchedule,
    estimate_sir_step_error, estimate_sis_step_error, simulate_seir, simulate_seirs, simulate_sir,
    simulate_sirs, simulate_sis,
};

const SIR: SirParameters = SirParameters {
    beta_per_day: 0.3,
    gamma_per_day: 0.1,
    mu_per_day: 0.0,
};

const SIR0: SirState = SirState {
    susceptible: 990.0,
    infected: 10.0,
    recovered: 0.0,
};

const SEIR: SeirParameters = SeirParameters {
    beta_per_day: 0.3,
    sigma_per_day: 0.2,
    gamma_per_day: 0.1,
    mu_per_day: 0.0,
};

const SEIR0: SeirState = SeirState {
    susceptible: 980.0,
    exposed: 10.0,
    infected: 10.0,
    recovered: 0.0,
};

const SIS: SisParameters = SisParameters {
    beta_per_day: 0.3,
    gamma_per_day: 0.1,
};

const SIS0: SisState = SisState {
    susceptible: 990.0,
    infected: 10.0,
};

const SIRS: SirsParameters = SirsParameters {
    beta_per_day: 0.3,
    gamma_per_day: 0.1,
    omega_per_day: 0.01,
    mu_per_day: 0.0,
};

const SEIRS: SeirsParameters = SeirsParameters {
    beta_per_day: 0.3,
    sigma_per_day: 0.2,
    gamma_per_day: 0.1,
    omega_per_day: 0.01,
    mu_per_day: 0.0,
};

/// Everyone susceptible and nobody infected, so only vaccination and waning move people.
const SIR_ALL_SUSCEPTIBLE: SirState = SirState {
    susceptible: 1000.0,
    infected: 0.0,
    recovered: 0.0,
};

const SEIR_ALL_SUSCEPTIBLE: SeirState = SeirState {
    susceptible: 1000.0,
    exposed: 0.0,
    infected: 0.0,
    recovered: 0.0,
};

fn settings(duration_days: f64, step_days: f64) -> SimulationSettings {
    SimulationSettings::new(duration_days, step_days).unwrap()
}

fn vaccinated(duration_days: f64, step_days: f64, changes: &[(f64, f64)]) -> SimulationSettings {
    settings(duration_days, step_days)
        .with_vaccination_schedule(VaccinationSchedule::new(changes).unwrap())
        .unwrap()
}

#[test]
fn vaccination_schedule_rejects_invalid_changes() {
    for changes in [
        &[(-1.0, 0.1)][..],
        &[(f64::NAN, 0.1)],
        &[(f64::INFINITY, 0.1)],
        &[(5.0, 0.1), (5.0, 0.2)],
        &[(5.0, 0.1), (3.0, 0.2)],
        &[(5.0, -0.1)],
        &[(5.0, f64::NAN)],
        &[(5.0, f64::INFINITY)],
    ] {
        assert_eq!(
            VaccinationSchedule::new(changes),
            Err(SimulationError::InvalidSchedule),
            "{changes:?}"
        );
    }
    // No changes, a change on day 0 (unlike a transmission schedule), and a
    // rate of 0 are valid.
    assert!(VaccinationSchedule::new(&[]).is_ok());
    assert!(VaccinationSchedule::new(&[(0.0, 0.1)]).is_ok());
    assert!(VaccinationSchedule::new(&[(3.0, 0.0)]).is_ok());
}

#[test]
fn vaccination_rate_is_zero_before_the_first_change_and_holds_until_the_next() {
    let schedule = VaccinationSchedule::new(&[(10.0, 0.05), (30.0, 0.0)]).unwrap();
    assert_eq!(schedule.rate_at(0.0), 0.0);
    assert_eq!(schedule.rate_at(9.9), 0.0);
    assert_eq!(schedule.rate_at(10.0), 0.05);
    assert_eq!(schedule.rate_at(29.0), 0.05);
    assert_eq!(schedule.rate_at(30.0), 0.0);
}

#[test]
fn settings_reject_vaccination_changes_off_the_step_grid() {
    let schedule = VaccinationSchedule::new(&[(10.1, 0.05)]).unwrap();
    assert_eq!(
        settings(100.0, 0.25).with_vaccination_schedule(schedule),
        Err(SimulationError::ScheduleChangeOffStepGrid { day: 10.1 })
    );
    // Day 0 is always on the grid.
    let from_start = VaccinationSchedule::new(&[(0.0, 0.05)]).unwrap();
    assert!(
        settings(100.0, 0.3)
            .with_vaccination_schedule(from_start)
            .is_ok()
    );
}

#[test]
fn no_vaccination_leaves_the_run_unchanged() {
    let plain = settings(200.0, 0.5);
    let empty = vaccinated(200.0, 0.5, &[]);
    let zero = vaccinated(200.0, 0.5, &[(5.0, 0.0)]);
    for with in [&empty, &zero] {
        assert_eq!(
            simulate_sir(SIR, SIR0, plain.clone()),
            simulate_sir(SIR, SIR0, with.clone())
        );
        assert_eq!(
            simulate_seir(SEIR, SEIR0, plain.clone()),
            simulate_seir(SEIR, SEIR0, with.clone())
        );
        assert_eq!(
            simulate_sirs(SIRS, SIR0, plain.clone()),
            simulate_sirs(SIRS, SIR0, with.clone())
        );
        assert_eq!(
            simulate_seirs(SEIRS, SEIR0, plain.clone()),
            simulate_seirs(SEIRS, SEIR0, with.clone())
        );
    }
    assert_eq!(
        simulate_sis(SIS, SIS0, plain.clone()),
        simulate_sis(SIS, SIS0, empty)
    );
}

#[test]
fn vaccination_alone_empties_susceptibles_exponentially() {
    let rate = 0.05;
    let with = || vaccinated(100.0, 0.25, &[(0.0, rate)]);
    let sir = SirParameters {
        beta_per_day: 0.0,
        gamma_per_day: 0.1,
        mu_per_day: 0.0,
    };
    let result = simulate_sir(sir, SIR_ALL_SUSCEPTIBLE, with()).unwrap();
    for observation in &result.trajectory {
        let state = observation.state;
        let exact = 1000.0 * (-rate * observation.time_days).exp();
        assert!(
            (state.susceptible - exact).abs() < 1e-6,
            "day {}: {} vs {exact}",
            observation.time_days,
            state.susceptible
        );
        assert!((state.recovered - (1000.0 - state.susceptible)).abs() < 1e-9);
        // Vaccination is not infection.
        assert_eq!(observation.cumulative_infections, 0.0);
    }

    let seir = SeirParameters {
        beta_per_day: 0.0,
        sigma_per_day: 0.2,
        gamma_per_day: 0.1,
        mu_per_day: 0.0,
    };
    let result = simulate_seir(seir, SEIR_ALL_SUSCEPTIBLE, with()).unwrap();
    for observation in &result.trajectory {
        let state = observation.state;
        let exact = 1000.0 * (-rate * observation.time_days).exp();
        assert!((state.susceptible - exact).abs() < 1e-6);
        assert!((state.recovered - (1000.0 - state.susceptible)).abs() < 1e-9);
        assert_eq!(observation.cumulative_infections, 0.0);
    }
}

#[test]
fn waning_and_vaccination_settle_to_their_balance() {
    let (rate, omega) = (0.05, 0.02);
    let with = || vaccinated(100.0, 0.25, &[(0.0, rate)]);
    // S' = -nu S + omega (N - S), so S relaxes to N omega / (nu + omega).
    let balance = 1000.0 * omega / (rate + omega);
    let exact = |t: f64| balance + (1000.0 - balance) * (-(rate + omega) * t).exp();

    let sirs = SirsParameters {
        beta_per_day: 0.0,
        gamma_per_day: 0.1,
        omega_per_day: omega,
        mu_per_day: 0.0,
    };
    let result = simulate_sirs(sirs, SIR_ALL_SUSCEPTIBLE, with()).unwrap();
    for observation in &result.trajectory {
        let expected = exact(observation.time_days);
        assert!(
            (observation.state.susceptible - expected).abs() < 1e-6,
            "day {}: {} vs {expected}",
            observation.time_days,
            observation.state.susceptible
        );
    }

    let seirs = SeirsParameters {
        beta_per_day: 0.0,
        sigma_per_day: 0.2,
        gamma_per_day: 0.1,
        omega_per_day: omega,
        mu_per_day: 0.0,
    };
    let result = simulate_seirs(seirs, SEIR_ALL_SUSCEPTIBLE, with()).unwrap();
    for observation in &result.trajectory {
        let expected = exact(observation.time_days);
        assert!((observation.state.susceptible - expected).abs() < 1e-6);
    }
}

#[test]
fn vaccination_from_day_20_changes_nothing_before_day_20() {
    let plain = simulate_sir(SIR, SIR0, settings(160.0, 0.25)).unwrap();
    let campaign = simulate_sir(SIR, SIR0, vaccinated(160.0, 0.25, &[(20.0, 0.02)])).unwrap();
    let mut compared = 0;
    for (a, b) in plain.trajectory.iter().zip(&campaign.trajectory) {
        assert_eq!(a.time_days, b.time_days);
        if a.time_days <= 20.0 {
            assert_eq!(a, b);
            compared += 1;
        }
    }
    assert_eq!(compared, 81);
    let last =
        |result: &episim_core::SimulationResult<SirState>| result.trajectory.last().unwrap().state;
    assert!(last(&campaign).infected < last(&plain).infected);
    assert!(
        campaign.trajectory.last().unwrap().cumulative_infections
            < plain.trajectory.last().unwrap().cumulative_infections
    );
}

#[test]
fn vaccination_has_no_final_size() {
    let plain = simulate_sir(SIR, SIR0, settings(160.0, 0.25)).unwrap();
    let campaign = simulate_sir(SIR, SIR0, vaccinated(160.0, 0.25, &[(0.0, 0.01)])).unwrap();
    assert!(plain.metrics.final_size_fraction.is_some());
    assert_eq!(campaign.metrics.final_size_fraction, None);
    assert_eq!(
        campaign.metrics.basic_reproduction_number,
        plain.metrics.basic_reproduction_number
    );
    assert_eq!(
        campaign.metrics.herd_immunity_threshold,
        plain.metrics.herd_immunity_threshold
    );
}

#[test]
fn sis_rejects_vaccination() {
    let campaign = || vaccinated(100.0, 0.25, &[(0.0, 0.01)]);
    assert_eq!(
        simulate_sis(SIS, SIS0, campaign()),
        Err(SimulationError::VaccinationWithoutImmunity)
    );
    assert_eq!(
        estimate_sis_step_error(SIS, SIS0, campaign()),
        Err(SimulationError::VaccinationWithoutImmunity)
    );
    // A schedule that never vaccinates is accepted and changes nothing.
    assert_eq!(
        simulate_sis(SIS, SIS0, vaccinated(100.0, 0.25, &[(5.0, 0.0)])),
        simulate_sis(SIS, SIS0, settings(100.0, 0.25))
    );
}

#[test]
fn stability_limit_counts_the_largest_vaccination_rate_one_and_a_quarter_times() {
    let changes = [(0.0, 0.2), (10.0, 1.0)];
    // max(beta, gamma) + 1.25 * largest rate = 0.3 + 1.25, times a step of 2,
    // exceeds 2.
    assert_eq!(
        simulate_sir(SIR, SIR0, vaccinated(40.0, 2.0, &changes)),
        Err(SimulationError::TimeStepTooLarge {
            max_step_days: 2.0 / (0.3 + 1.25 * 1.0)
        })
    );
    // A change at the end of the run never takes effect: 0.3 + 1.25 * 0.2 is
    // fine.
    assert!(simulate_sir(SIR, SIR0, vaccinated(10.0, 2.0, &changes)).is_ok());
}

#[test]
fn stability_limit_rejects_a_step_that_vaccinates_most_of_the_population_inaccurately() {
    // Found by the vaccination stability evidence with a limit of
    // fastest rate + vaccination rate. The sum of the rates is 1.98 per day, so
    // a one-day step was accepted, but on the last day vaccination at 1.52 per
    // day moves most of the population, and one RK4 step keeps 34% of the
    // susceptibles where the exact flow keeps 14%: the run ended 0.1025 N
    // away from a fine one.
    let parameters = SirsParameters {
        beta_per_day: 0.008038328867017252,
        gamma_per_day: 0.1550932250794995,
        omega_per_day: 0.29745673276808854,
        mu_per_day: 0.0,
    };
    let initial = SirState {
        susceptible: 343.19838227169055,
        infected: 483.14762901743836,
        recovered: 173.65398871087103,
    };
    let changes = [(23.0, 1.5232808904083284), (56.0, 1.0414896181523285)];
    let fastest = parameters.beta_per_day
        + parameters.gamma_per_day
        + parameters.omega_per_day
        + 1.25 * changes[0].1;
    assert_eq!(
        simulate_sirs(parameters, initial, vaccinated(24.0, 1.0, &changes)),
        Err(SimulationError::TimeStepTooLarge {
            max_step_days: 2.0 / fastest
        })
    );
    // At a step the limit accepts, the run stays close to a fine one.
    let run = simulate_sirs(parameters, initial, vaccinated(24.0, 0.5, &changes)).unwrap();
    let fine = simulate_sirs(parameters, initial, vaccinated(24.0, 1.0 / 64.0, &changes)).unwrap();
    let (last, reference) = (
        run.trajectory.last().unwrap().state,
        fine.trajectory.last().unwrap().state,
    );
    assert!((last.susceptible - reference.susceptible).abs() < 0.01 * 1000.0);
}

/// Final infected fraction of a long run, and the reported endemic prevalence.
fn endemic<S: Copy>(
    result: Result<episim_core::SimulationResult<S>, SimulationError>,
    infected: impl Fn(S) -> f64,
) -> (f64, f64) {
    let result = result.unwrap();
    (
        infected(result.trajectory.last().unwrap().state) / 1000.0,
        result.metrics.endemic_prevalence.unwrap(),
    )
}

#[test]
fn endemic_prevalence_accounts_for_vaccination() {
    let long = |rate: f64| {
        vaccinated(4000.0, 0.5, &[(0.0, rate)])
            .with_record_every(100)
            .unwrap()
    };
    let (gamma, sigma, omega): (f64, f64, f64) = (0.1, 0.2, 0.01);
    let s = 1.0 / 3.0;

    // Low rate: the infection stays endemic at a lower level.
    let nu = 0.002;
    let sirs_expected = (1.0 - s - nu / omega * s) / (1.0 + gamma / omega);
    assert!((sirs_expected - 0.6 / 11.0).abs() < 1e-12);
    let (observed, reported) = endemic(simulate_sirs(SIRS, SIR0, long(nu)), |state| state.infected);
    assert!((reported - sirs_expected).abs() < 1e-12, "{reported}");
    assert!(
        (observed - reported).abs() < 1e-6,
        "{observed} vs {reported}"
    );

    let seirs_expected = (1.0 - s - nu / omega * s) / (1.0 + gamma / sigma + gamma / omega);
    let (observed, reported) = endemic(simulate_seirs(SEIRS, SEIR0, long(nu)), |state| {
        state.infected
    });
    assert!((reported - seirs_expected).abs() < 1e-12, "{reported}");
    assert!(
        (observed - reported).abs() < 1e-6,
        "{observed} vs {reported}"
    );

    // High rate: omega (1 - s) < nu s, so vaccination eliminates the infection.
    let (observed, reported) = endemic(simulate_sirs(SIRS, SIR0, long(0.05)), |state| {
        state.infected
    });
    assert_eq!(reported, 0.0);
    assert!(observed < 1e-6, "{observed}");
    let (observed, reported) = endemic(simulate_seirs(SEIRS, SEIR0, long(0.05)), |state| {
        state.infected
    });
    assert_eq!(reported, 0.0);
    assert!(observed < 1e-6, "{observed}");
}

#[test]
fn step_error_estimate_works_with_vaccination() {
    let estimate =
        estimate_sir_step_error(SIR, SIR0, vaccinated(160.0, 0.25, &[(0.0, 0.01)])).unwrap();
    assert!(estimate.max_absolute_error < 1e-3);
}

/// A campaign from day 10 to day 60 at 2% of susceptibles a day.
fn campaign() -> VaccinationSchedule {
    VaccinationSchedule::new(&[(10.0, 0.02), (60.0, 0.0)]).unwrap()
}

fn both_solvers() -> [SimulationSettings; 2] {
    [
        SimulationSettings::new(160.0, 0.25)
            .unwrap()
            .with_vaccination_schedule(campaign())
            .unwrap(),
        SimulationSettings::adaptive(160.0, 1.0)
            .unwrap()
            .with_vaccination_schedule(campaign())
            .unwrap(),
    ]
}

#[test]
fn vaccinations_are_counted_and_reach_the_metric() {
    for settings in both_solvers() {
        let result = simulate_sir(SIR, SIR0, settings).unwrap();
        let counts: Vec<f64> = result
            .trajectory
            .iter()
            .map(|observation| observation.cumulative_vaccinations)
            .collect();
        assert_eq!(counts[0], 0.0);
        assert!(counts.windows(2).all(|pair| pair[1] >= pair[0]));
        assert!(*counts.last().unwrap() > 100.0, "{counts:?}");
        assert_eq!(
            *counts.last().unwrap(),
            result.metrics.cumulative_vaccinations
        );
    }
}

/// Without births, everyone who leaves the susceptibles of SIR and SEIR is
/// infected or vaccinated: `S(0) - S(t) = C(t) + W(t)`.
#[test]
fn susceptibles_lost_are_infections_plus_vaccinations() {
    for settings in both_solvers() {
        let sir = simulate_sir(SIR, SIR0, settings.clone()).unwrap();
        for observation in &sir.trajectory {
            let lost = SIR0.susceptible - observation.state.susceptible;
            let counted = observation.cumulative_infections + observation.cumulative_vaccinations;
            assert!((lost - counted).abs() < 1e-9, "{lost} against {counted}");
        }
        let seir = simulate_seir(SEIR, SEIR0, settings).unwrap();
        for observation in &seir.trajectory {
            let lost = SEIR0.susceptible - observation.state.susceptible;
            let counted = observation.cumulative_infections + observation.cumulative_vaccinations;
            assert!((lost - counted).abs() < 1e-9, "{lost} against {counted}");
        }
    }
}

#[test]
fn vaccinations_never_fall_under_waning() {
    let sirs = SirsParameters {
        beta_per_day: 0.3,
        gamma_per_day: 0.1,
        omega_per_day: 0.05,
        mu_per_day: 0.0,
    };
    let seirs = SeirsParameters {
        beta_per_day: 0.3,
        sigma_per_day: 0.2,
        gamma_per_day: 0.1,
        omega_per_day: 0.05,
        mu_per_day: 0.0,
    };
    for settings in both_solvers() {
        let counts = |trajectory: Vec<f64>| {
            assert!(trajectory.windows(2).all(|pair| pair[1] >= pair[0]));
            assert!(*trajectory.last().unwrap() > 0.0);
        };
        counts(
            simulate_sirs(sirs, SIR0, settings.clone())
                .unwrap()
                .trajectory
                .iter()
                .map(|observation| observation.cumulative_vaccinations)
                .collect(),
        );
        counts(
            simulate_seirs(seirs, SEIR0, settings)
                .unwrap()
                .trajectory
                .iter()
                .map(|observation| observation.cumulative_vaccinations)
                .collect(),
        );
    }
}

#[test]
fn no_vaccinations_are_counted_without_a_schedule() {
    let sirs = SirsParameters {
        beta_per_day: 0.3,
        gamma_per_day: 0.1,
        omega_per_day: 0.05,
        mu_per_day: 0.0,
    };
    let seirs = SeirsParameters {
        beta_per_day: 0.3,
        sigma_per_day: 0.2,
        gamma_per_day: 0.1,
        omega_per_day: 0.05,
        mu_per_day: 0.0,
    };
    for settings in [
        SimulationSettings::new(160.0, 0.25).unwrap(),
        SimulationSettings::adaptive(160.0, 1.0).unwrap(),
    ] {
        let zero = |counts: Vec<f64>, metric: f64| {
            assert!(counts.iter().all(|&count| count == 0.0));
            assert_eq!(metric, 0.0);
        };
        let sir = simulate_sir(SIR, SIR0, settings.clone()).unwrap();
        zero(
            sir.trajectory
                .iter()
                .map(|o| o.cumulative_vaccinations)
                .collect(),
            sir.metrics.cumulative_vaccinations,
        );
        let seir = simulate_seir(SEIR, SEIR0, settings.clone()).unwrap();
        zero(
            seir.trajectory
                .iter()
                .map(|o| o.cumulative_vaccinations)
                .collect(),
            seir.metrics.cumulative_vaccinations,
        );
        let sis = simulate_sis(SIS, SIS0, settings.clone()).unwrap();
        zero(
            sis.trajectory
                .iter()
                .map(|o| o.cumulative_vaccinations)
                .collect(),
            sis.metrics.cumulative_vaccinations,
        );
        let run = simulate_sirs(sirs, SIR0, settings.clone()).unwrap();
        zero(
            run.trajectory
                .iter()
                .map(|o| o.cumulative_vaccinations)
                .collect(),
            run.metrics.cumulative_vaccinations,
        );
        let run = simulate_seirs(seirs, SEIR0, settings).unwrap();
        zero(
            run.trajectory
                .iter()
                .map(|o| o.cumulative_vaccinations)
                .collect(),
            run.metrics.cumulative_vaccinations,
        );
    }
}
