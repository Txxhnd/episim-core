use episim_core::{SimulationError, SimulationSettings, SirParameters, SirState, simulate_sir};

#[test]
fn settings_accepts_positive_finite_duration_and_step() {
    let settings = SimulationSettings::new(10.0, 0.25).unwrap();
    assert_eq!(settings.duration_days(), 10.0);
    assert_eq!(settings.step_days(), Some(0.25));
}

#[test]
fn settings_rejects_zero_negative_nan_and_infinite_duration() {
    for duration in [0.0, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(
            SimulationSettings::new(duration, 1.0),
            Err(SimulationError::InvalidDuration),
            "duration {duration}"
        );
    }
}

#[test]
fn settings_rejects_zero_negative_nan_and_infinite_step() {
    for step in [0.0, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(
            SimulationSettings::new(10.0, step),
            Err(SimulationError::InvalidTimeStep),
            "step {step}"
        );
    }
}

#[test]
fn settings_defaults_to_one_million_max_steps() {
    let settings = SimulationSettings::new(10.0, 1.0).unwrap();
    assert_eq!(settings.max_steps(), 1_000_000);
}

#[test]
fn settings_rejects_zero_max_steps() {
    let settings = SimulationSettings::new(10.0, 1.0).unwrap();
    assert_eq!(
        settings.with_max_steps(0),
        Err(SimulationError::InvalidMaximumSteps)
    );
}

#[test]
fn settings_accepts_explicit_positive_max_steps() {
    let settings = SimulationSettings::new(10.0, 0.25)
        .unwrap()
        .with_max_steps(5_000_000)
        .unwrap();
    assert_eq!(settings.max_steps(), 5_000_000);
    assert_eq!(settings.duration_days(), 10.0);
    assert_eq!(settings.step_days(), Some(0.25));
}

#[test]
fn settings_records_every_step_by_default() {
    let settings = SimulationSettings::new(10.0, 1.0).unwrap();
    assert_eq!(settings.record_every(), Some(1));
}

#[test]
fn settings_rejects_zero_record_interval() {
    let settings = SimulationSettings::new(10.0, 1.0).unwrap();
    assert_eq!(
        settings.with_record_every(0),
        Err(SimulationError::InvalidRecordInterval)
    );
}

#[test]
fn settings_accepts_explicit_record_interval() {
    let settings = SimulationSettings::new(10.0, 0.25)
        .unwrap()
        .with_max_steps(5_000_000)
        .unwrap()
        .with_record_every(4)
        .unwrap();
    assert_eq!(settings.record_every(), Some(4));
    assert_eq!(settings.max_steps(), 5_000_000);
    assert_eq!(settings.duration_days(), 10.0);
    assert_eq!(settings.step_days(), Some(0.25));
}

#[test]
fn fixed_step_runs_reject_no_steps() {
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
    let settings = SimulationSettings::new(10.0, 0.25).unwrap();
    let diagnostics = simulate_sir(parameters, initial_state, settings)
        .unwrap()
        .diagnostics;
    // A fixed-step run has no error control, so it never repeats a step.
    assert_eq!(diagnostics.rejected_steps, 0);
    assert_eq!(diagnostics.steps_executed, 40);
}
