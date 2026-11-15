use episim_core::{
    Observation, SimulationError, SimulationResult, SimulationSettings, SirParameters, SirState,
    SisParameters, SisState, TransmissionSchedule, VaccinationSchedule, estimate_sir_step_error,
    simulate_sir, simulate_sis,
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

const SIS: SisParameters = SisParameters {
    beta_per_day: 0.3,
    gamma_per_day: 0.1,
};

const SIS0: SisState = SisState {
    susceptible: 990.0,
    infected: 10.0,
};

fn adaptive(duration_days: f64, record_interval_days: f64) -> SimulationSettings {
    SimulationSettings::adaptive(duration_days, record_interval_days).unwrap()
}

type SirRun = SimulationResult<SirState>;

/// RK4 at 1/1024 day, one observation per day.
fn reference(duration_days: f64) -> SirRun {
    let settings = SimulationSettings::new(duration_days, 1.0 / 1024.0)
        .unwrap()
        .with_record_every(1024)
        .unwrap();
    simulate_sir(SIR, SIR0, settings).unwrap()
}

fn entries(observation: &Observation<SirState>) -> [f64; 4] {
    let state = observation.state;
    [
        state.susceptible,
        state.infected,
        state.recovered,
        observation.cumulative_infections,
    ]
}

/// Largest absolute difference over the compartments and the cumulative
/// infections of two trajectories recorded at the same times.
fn max_error(a: &SirRun, b: &SirRun) -> f64 {
    assert_eq!(a.trajectory.len(), b.trajectory.len());
    let mut worst = 0.0_f64;
    for (x, y) in a.trajectory.iter().zip(&b.trajectory) {
        assert_eq!(x.time_days, y.time_days);
        let (x, y) = (entries(x), entries(y));
        for index in 0..4 {
            worst = worst.max((x[index] - y[index]).abs());
        }
    }
    worst
}

fn times<S>(result: &SimulationResult<S>) -> Vec<f64> {
    result.trajectory.iter().map(|o| o.time_days).collect()
}

#[test]
fn adaptive_settings_validate_their_inputs() {
    for duration in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            SimulationSettings::adaptive(duration, 1.0),
            Err(SimulationError::InvalidDuration)
        );
    }
    for interval in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            SimulationSettings::adaptive(10.0, interval),
            Err(SimulationError::InvalidRecordInterval)
        );
    }
}

#[test]
fn adaptive_settings_report_their_values() {
    let settings = adaptive(160.0, 1.0);
    assert_eq!(settings.duration_days(), 160.0);
    assert_eq!(settings.step_days(), None);
    assert_eq!(settings.record_every(), None);
    assert_eq!(settings.record_interval_days(), Some(1.0));
    assert_eq!(settings.relative_tolerance(), Some(1e-6));
    assert_eq!(settings.absolute_tolerance_fraction(), Some(1e-15));
    assert_eq!(settings.max_steps(), 1_000_000);

    let fixed = SimulationSettings::new(160.0, 0.25).unwrap();
    assert_eq!(fixed.record_interval_days(), None);
    assert_eq!(fixed.relative_tolerance(), None);
    assert_eq!(fixed.absolute_tolerance_fraction(), None);
}

#[test]
fn tolerances_are_validated_and_belong_to_adaptive_settings() {
    let settings = adaptive(160.0, 1.0).with_tolerances(1e-8, 1e-11).unwrap();
    assert_eq!(settings.relative_tolerance(), Some(1e-8));
    assert_eq!(settings.absolute_tolerance_fraction(), Some(1e-11));

    for invalid in [0.0, -1e-6, f64::NAN, f64::INFINITY] {
        assert_eq!(
            adaptive(160.0, 1.0).with_tolerances(invalid, 1e-9),
            Err(SimulationError::InvalidTolerance)
        );
        assert_eq!(
            adaptive(160.0, 1.0).with_tolerances(1e-6, invalid),
            Err(SimulationError::InvalidTolerance)
        );
    }
    // Fixed-step settings have no tolerances.
    assert_eq!(
        SimulationSettings::new(160.0, 0.25)
            .unwrap()
            .with_tolerances(1e-6, 1e-9),
        Err(SimulationError::InvalidTolerance)
    );
}

#[test]
fn adaptive_settings_have_no_record_every() {
    assert_eq!(
        adaptive(160.0, 1.0).with_record_every(2),
        Err(SimulationError::InvalidRecordInterval)
    );
}

#[test]
fn adaptive_run_records_on_the_interval_and_ends_at_the_duration() {
    let run = simulate_sir(SIR, SIR0, adaptive(10.5, 1.0)).unwrap();
    assert_eq!(
        times(&run),
        [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 10.5]
    );

    // 2.7 / 0.3 is 9.000000000000002: nine intervals, not ten.
    let run = simulate_sir(SIR, SIR0, adaptive(2.7, 0.3)).unwrap();
    assert_eq!(run.trajectory.len(), 10);
    assert_eq!(run.trajectory.last().unwrap().time_days, 2.7);

    // An interval longer than the run records the start and the end.
    let run = simulate_sir(SIR, SIR0, adaptive(0.5, 1.0)).unwrap();
    assert_eq!(times(&run), [0.0, 0.5]);
}

#[test]
fn too_many_records_exceed_the_step_limit() {
    // A billion records, above the default limit of a million.
    assert_eq!(
        simulate_sir(SIR, SIR0, adaptive(1e6, 1e-3)),
        Err(SimulationError::StepLimitExceeded)
    );
}

#[test]
fn default_tolerances_keep_sir_within_a_thousandth_of_a_person() {
    let run = simulate_sir(SIR, SIR0, adaptive(160.0, 1.0)).unwrap();
    let error = max_error(&run, &reference(160.0));
    println!("default tolerances, SIR 160 days: {error:.2e} people");
    assert!(error < 1e-3, "{error}");
}

#[test]
fn tighter_tolerances_give_a_smaller_error() {
    let reference = reference(160.0);
    let default = max_error(
        &simulate_sir(SIR, SIR0, adaptive(160.0, 1.0)).unwrap(),
        &reference,
    );
    let tight = adaptive(160.0, 1.0).with_tolerances(1e-8, 1e-15).unwrap();
    let error = max_error(&simulate_sir(SIR, SIR0, tight).unwrap(), &reference);
    println!("relative tolerance 1e-8, SIR 160 days: {error:.2e} people");
    assert!(error < 1e-5, "{error}");
    assert!(error < default);
}

#[test]
fn adaptive_sis_follows_the_logistic_solution() {
    let run = simulate_sis(SIS, SIS0, adaptive(160.0, 1.0)).unwrap();
    let (beta, gamma, population, infected0) = (0.3_f64, 0.1_f64, 1000.0_f64, 10.0_f64);
    let capacity = population * (1.0 - gamma / beta);
    let mut worst = 0.0_f64;
    for observation in &run.trajectory {
        let exact = capacity
            / (1.0
                + (capacity / infected0 - 1.0) * (-(beta - gamma) * observation.time_days).exp());
        worst = worst.max((observation.state.infected - exact).abs());
    }
    println!("default tolerances, SIS against the logistic solution: {worst:.2e} people");
    assert!(worst < 1e-2, "{worst}");
}

#[test]
fn adaptive_metrics_match_a_fine_fixed_step_run() {
    let run = simulate_sir(SIR, SIR0, adaptive(160.0, 1.0))
        .unwrap()
        .metrics;
    let fine = SimulationSettings::new(160.0, 1.0 / 64.0)
        .unwrap()
        .with_record_every(64)
        .unwrap();
    let fine = simulate_sir(SIR, SIR0, fine).unwrap().metrics;
    assert_eq!(
        run.basic_reproduction_number,
        fine.basic_reproduction_number
    );
    assert_eq!(run.herd_immunity_threshold, fine.herd_immunity_threshold);
    assert_eq!(run.final_size_fraction, fine.final_size_fraction);
    assert!((run.peak_infectious - fine.peak_infectious).abs() < 1e-3);
    assert_eq!(
        run.peak_infectious_time_days,
        fine.peak_infectious_time_days
    );
    assert!((run.cumulative_incidence_fraction - fine.cumulative_incidence_fraction).abs() < 1e-5);
}

#[test]
fn adaptive_runs_are_deterministic() {
    assert_eq!(
        simulate_sir(SIR, SIR0, adaptive(160.0, 1.0)),
        simulate_sir(SIR, SIR0, adaptive(160.0, 1.0))
    );
}

#[test]
fn schedule_changes_may_fall_on_any_day() {
    let lockdown = || TransmissionSchedule::new(&[(20.3, 0.4), (50.7, 1.0)]).unwrap();
    // A quarter-day grid does not contain day 20.3.
    assert_eq!(
        SimulationSettings::new(160.0, 0.25)
            .unwrap()
            .with_transmission_schedule(lockdown()),
        Err(SimulationError::ScheduleChangeOffStepGrid { day: 20.3 })
    );

    let settings = adaptive(160.0, 1.0)
        .with_transmission_schedule(lockdown())
        .unwrap();
    let run = simulate_sir(SIR, SIR0, settings).unwrap();
    // A grid of 1/1000 day contains both change days.
    let fine = SimulationSettings::new(160.0, 1e-3)
        .unwrap()
        .with_record_every(1000)
        .unwrap()
        .with_transmission_schedule(lockdown())
        .unwrap();
    let error = max_error(&run, &simulate_sir(SIR, SIR0, fine).unwrap());
    println!("lockdown on days 20.3 and 50.7: {error:.2e} people");
    assert!(error < 1e-3, "{error}");
}

#[test]
fn a_lockdown_that_nearly_ends_the_outbreak_does_not_spoil_its_regrowth() {
    // Found by the adaptive stability evidence with an absolute tolerance of
    // 1e-9 of the population, a millionth of a person here. Ten days at 7% of
    // the contacts take the infected down to 3.5e-7 people; below the
    // absolute tolerance the solver no longer held their relative error, was
    // 0.5% off by day 12, and the outbreak that regrew from them was 0.6
    // people off on day 30.
    let parameters = SirParameters {
        beta_per_day: 1.975006213841603,
        gamma_per_day: 1.8439391768340605,
        mu_per_day: 0.0,
    };
    let initial = SirState {
        susceptible: 832.761575735257,
        infected: 8.42458185836611,
        recovered: 158.81384240637692,
    };
    let lockdown = || {
        TransmissionSchedule::new(&[(2.5, 0.07175418755562335), (12.5, 1.9751343209298289)])
            .unwrap()
    };
    let adaptive = adaptive(30.0, 1.0)
        .with_transmission_schedule(lockdown())
        .unwrap();
    let fine = SimulationSettings::new(30.0, 1.0 / 64.0)
        .unwrap()
        .with_record_every(64)
        .unwrap()
        .with_transmission_schedule(lockdown())
        .unwrap();
    let run = simulate_sir(parameters, initial, adaptive).unwrap();
    let fine = simulate_sir(parameters, initial, fine).unwrap();
    // Mid-lockdown the infected are far below a person and still right to
    // a relative 1e-4.
    let (low, exact) = (
        run.trajectory[12].state.infected,
        fine.trajectory[12].state.infected,
    );
    assert!(exact < 1e-6);
    assert!((low - exact).abs() < 1e-4 * exact, "{low} against {exact}");
    let error = max_error(&run, &fine);
    println!("lockdown to 3.5e-7 infected, then regrowth: {error:.2e} people");
    assert!(error < 1e-2, "{error}");
}

#[test]
fn vaccination_changes_may_fall_on_any_day() {
    let parameters = SirParameters {
        beta_per_day: 0.0,
        gamma_per_day: 0.1,
        mu_per_day: 0.0,
    };
    let initial = SirState {
        susceptible: 1000.0,
        infected: 0.0,
        recovered: 0.0,
    };
    let settings = adaptive(100.0, 1.0)
        .with_vaccination_schedule(VaccinationSchedule::new(&[(10.1, 0.05)]).unwrap())
        .unwrap();
    let run = simulate_sir(parameters, initial, settings).unwrap();
    let mut worst = 0.0_f64;
    for observation in &run.trajectory {
        let since = (observation.time_days - 10.1).max(0.0);
        let exact = 1000.0 * (-0.05 * since).exp();
        worst = worst.max((observation.state.susceptible - exact).abs());
        assert_eq!(observation.cumulative_infections, 0.0);
    }
    println!("vaccination from day 10.1: {worst:.2e} people");
    assert!(worst < 1e-2, "{worst}");
}

#[test]
fn sis_still_rejects_vaccination() {
    let settings = adaptive(100.0, 1.0)
        .with_vaccination_schedule(VaccinationSchedule::new(&[(0.0, 0.01)]).unwrap())
        .unwrap();
    assert_eq!(
        simulate_sis(SIS, SIS0, settings),
        Err(SimulationError::VaccinationWithoutImmunity)
    );
}

#[test]
fn adaptive_runs_have_no_step_to_reject() {
    let parameters = SirParameters {
        beta_per_day: 0.0,
        gamma_per_day: 3.0,
        mu_per_day: 0.0,
    };
    let initial = SirState {
        susceptible: 0.0,
        infected: 1000.0,
        recovered: 0.0,
    };
    // gamma * step = 3 is past the fixed-step limit of 2.
    assert!(matches!(
        simulate_sir(
            parameters,
            initial,
            SimulationSettings::new(20.0, 1.0).unwrap()
        ),
        Err(SimulationError::TimeStepTooLarge { .. })
    ));

    let run = simulate_sir(parameters, initial, adaptive(20.0, 1.0)).unwrap();
    for pair in run.trajectory.windows(2) {
        assert!(
            pair[1].state.infected <= pair[0].state.infected,
            "day {}: {} after {}",
            pair[1].time_days,
            pair[1].state.infected,
            pair[0].state.infected
        );
    }
    assert!(run.trajectory.last().unwrap().state.infected < 1e-6);
}

#[test]
fn steps_are_capped_by_the_stability_limit() {
    // Long after the outbreak the error would allow very long steps, but no
    // step may exceed 2 / max(beta, gamma) = 6.67 days: 4000 / 6.67 = 600.
    let run = simulate_sir(SIR, SIR0, adaptive(4000.0, 100.0)).unwrap();
    assert!(
        run.diagnostics.steps_executed >= 600,
        "{}",
        run.diagnostics.steps_executed
    );
}

#[test]
fn step_limit_counts_accepted_and_rejected_steps() {
    let diagnostics = simulate_sir(SIR, SIR0, adaptive(160.0, 1.0))
        .unwrap()
        .diagnostics;
    println!(
        "default SIR run: {} accepted, {} rejected",
        diagnostics.steps_executed, diagnostics.rejected_steps
    );
    assert!(diagnostics.steps_executed + diagnostics.rejected_steps <= 1_000_000);
    assert_eq!(
        simulate_sir(SIR, SIR0, adaptive(160.0, 1.0).with_max_steps(5).unwrap()),
        Err(SimulationError::StepLimitExceeded)
    );
}

#[test]
fn adaptive_step_error_estimate_tracks_the_true_error() {
    let truth = max_error(
        &simulate_sir(SIR, SIR0, adaptive(160.0, 1.0)).unwrap(),
        &reference(160.0),
    );
    let estimate = estimate_sir_step_error(SIR, SIR0, adaptive(160.0, 1.0)).unwrap();
    println!(
        "true error {truth:.2e}, estimate {:.2e}",
        estimate.max_absolute_error
    );
    assert!(estimate.max_absolute_error > 0.5 * truth);
    assert!(estimate.max_absolute_error < 2.0 * truth);
    assert_eq!(
        estimate.max_relative_error,
        estimate.max_absolute_error / 1000.0
    );
}

#[test]
fn adaptive_step_error_estimate_does_not_apply_the_rk4_factor() {
    let run = simulate_sir(SIR, SIR0, adaptive(160.0, 1.0)).unwrap();
    let refined = adaptive(160.0, 1.0)
        .with_tolerances(1e-6 / 32.0, 1e-15 / 32.0)
        .unwrap();
    let refined = simulate_sir(SIR, SIR0, refined).unwrap();
    let estimate = estimate_sir_step_error(SIR, SIR0, adaptive(160.0, 1.0)).unwrap();
    assert_eq!(estimate.max_absolute_error, max_error(&run, &refined));
}
