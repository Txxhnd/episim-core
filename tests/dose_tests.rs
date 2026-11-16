use episim_core::{
    DoseSchedule, SimulationError, SimulationResult, SimulationSettings, SirParameters, SirState,
    SirsParameters, SisParameters, SisState, VaccinationSchedule, simulate_sir, simulate_sirs,
    simulate_sis,
};

const SIR0: SirState = SirState {
    susceptible: 990.0,
    infected: 10.0,
    recovered: 0.0,
};

fn no_transmission() -> SirParameters {
    SirParameters {
        beta_per_day: 0.0,
        gamma_per_day: 0.1,
        mu_per_day: 0.0,
    }
}

fn with_doses(settings: SimulationSettings, changes: &[(f64, f64)]) -> SimulationSettings {
    settings
        .with_dose_schedule(DoseSchedule::new(changes).unwrap())
        .unwrap()
}

fn both_solvers(duration: f64, changes: &[(f64, f64)]) -> [SimulationSettings; 2] {
    [
        with_doses(SimulationSettings::new(duration, 0.25).unwrap(), changes),
        with_doses(
            SimulationSettings::adaptive(duration, 1.0).unwrap(),
            changes,
        ),
    ]
}

#[test]
fn doses_without_transmission_draw_a_straight_line() {
    for settings in both_solvers(40.0, &[(0.0, 20.0)]) {
        let run = simulate_sir(no_transmission(), SIR0, settings).unwrap();
        for observation in &run.trajectory {
            let expected = 990.0 - 20.0 * observation.time_days;
            assert!(
                (observation.state.susceptible - expected).abs() < 1e-9,
                "day {}: {} against {expected}",
                observation.time_days,
                observation.state.susceptible
            );
        }
        assert!((run.metrics.cumulative_vaccinations - 800.0).abs() < 1e-9);
        assert_eq!(run.diagnostics.vaccination_depletions, 0);
        assert_eq!(run.diagnostics.first_vaccination_depletion_day, None);
    }
}

#[test]
fn a_campaign_stops_when_the_susceptibles_run_out() {
    for settings in both_solvers(100.0, &[(0.0, 20.0)]) {
        let run = simulate_sir(no_transmission(), SIR0, settings).unwrap();
        let day = run.diagnostics.first_vaccination_depletion_day.unwrap();
        assert!((day - 49.5).abs() < 1e-9, "{day}");
        assert_eq!(run.diagnostics.vaccination_depletions, 1);
        let last = run.trajectory.last().unwrap();
        assert!(
            (0.0..1e-9).contains(&last.state.susceptible),
            "{}",
            last.state.susceptible
        );
        assert!((run.metrics.cumulative_vaccinations - 990.0).abs() < 1e-9);
    }
}

/// The design study's campaign (`design/030-vaccination-detail.md`, Q3):
/// 16.5 doses a day, all of S by day 60 without infection. With infection
/// the susceptibles run out on day 39.169507756672, and the fixed step keeps
/// fourth-order accuracy across the event (the study measured ratios of
/// 15.07, 15.53 and 15.76).
#[test]
fn the_event_keeps_fourth_order_accuracy() {
    let parameters = SirParameters {
        beta_per_day: 0.3,
        gamma_per_day: 0.1,
        mu_per_day: 0.0,
    };
    let doses = [(0.0, 990.0 / 60.0)];
    let reference = simulate_sir(
        parameters,
        SIR0,
        with_doses(
            SimulationSettings::adaptive(160.0, 1.0)
                .unwrap()
                .with_tolerances(1e-12, 1e-15)
                .unwrap()
                .with_max_steps(10_000_000)
                .unwrap(),
            &doses,
        ),
    )
    .unwrap();
    let day = reference
        .diagnostics
        .first_vaccination_depletion_day
        .unwrap();
    assert!((day - 39.169507756672).abs() < 1e-8, "{day}");
    let at = |run: &SimulationResult<SirState>, day: f64| {
        let o = run
            .trajectory
            .iter()
            .find(|o| (o.time_days - day).abs() < 1e-9)
            .unwrap();
        [
            o.state.susceptible,
            o.state.infected,
            o.state.recovered,
            o.cumulative_infections,
            o.cumulative_vaccinations,
        ]
    };
    let error = |step: f64| {
        let run = simulate_sir(
            parameters,
            SIR0,
            with_doses(
                SimulationSettings::new(160.0, step)
                    .unwrap()
                    .with_record_every((1.0 / step).round() as usize)
                    .unwrap(),
                &doses,
            ),
        )
        .unwrap();
        [40.0, 160.0]
            .into_iter()
            .flat_map(|day| {
                at(&run, day)
                    .into_iter()
                    .zip(at(&reference, day))
                    .map(|(a, b)| (a - b).abs())
            })
            .fold(0.0, f64::max)
    };
    let errors: Vec<f64> = [0.5, 0.25, 0.125].into_iter().map(error).collect();
    for pair in errors.windows(2) {
        assert!(pair[0] / pair[1] >= 14.0, "errors {errors:?}");
    }
}

/// A campaign that ran out stays stopped while waning immunity brings
/// susceptibles back, and starts again at the schedule's next change.
#[test]
fn a_stopped_campaign_restarts_only_at_the_next_change() {
    let parameters = SirsParameters {
        beta_per_day: 0.3,
        gamma_per_day: 0.1,
        omega_per_day: 0.05,
        mu_per_day: 0.0,
    };
    // 100 doses a day outpace the waning, at most 0.05 * 1000 = 50 a day, so
    // each campaign runs out.
    for settings in both_solvers(120.0, &[(0.0, 100.0), (60.0, 100.0)]) {
        let run = simulate_sirs(parameters, SIR0, settings).unwrap();
        let first = run.diagnostics.first_vaccination_depletion_day.unwrap();
        assert!(first < 60.0, "{first}");
        assert_eq!(run.diagnostics.vaccination_depletions, 2);
        let counts: Vec<(f64, f64)> = run
            .trajectory
            .iter()
            .map(|o| (o.time_days, o.cumulative_vaccinations))
            .collect();
        let after_first: Vec<f64> = counts
            .iter()
            .filter(|&&(day, _)| day > first + 1.0 && day <= 60.0)
            .map(|&(_, count)| count)
            .collect();
        assert!(!after_first.is_empty());
        assert!(
            after_first.windows(2).all(|pair| pair[1] == pair[0]),
            "the count grew while the campaign was stopped"
        );
        let at_60 = counts.iter().find(|&&(day, _)| day == 60.0).unwrap().1;
        assert!(run.metrics.cumulative_vaccinations > at_60);
    }
}

#[test]
fn dose_and_rate_schedules_are_exclusive() {
    let doses = DoseSchedule::new(&[(0.0, 10.0)]).unwrap();
    let rate = VaccinationSchedule::new(&[(0.0, 0.01)]).unwrap();
    let settings = SimulationSettings::new(10.0, 0.25).unwrap();
    assert_eq!(
        settings
            .clone()
            .with_dose_schedule(doses.clone())
            .unwrap()
            .with_vaccination_schedule(rate.clone()),
        Err(SimulationError::ConflictingVaccinationSchedules)
    );
    assert_eq!(
        settings
            .clone()
            .with_vaccination_schedule(rate)
            .unwrap()
            .with_dose_schedule(doses.clone()),
        Err(SimulationError::ConflictingVaccinationSchedules)
    );
    assert_eq!(
        simulate_sis(
            SisParameters {
                beta_per_day: 0.3,
                gamma_per_day: 0.1,
            },
            SisState {
                susceptible: 990.0,
                infected: 10.0,
            },
            settings.with_dose_schedule(doses).unwrap()
        ),
        Err(SimulationError::VaccinationWithoutImmunity)
    );
}

#[test]
fn dose_changes_must_fall_on_the_step_grid() {
    let doses = DoseSchedule::new(&[(20.3, 10.0)]).unwrap();
    assert_eq!(
        SimulationSettings::new(100.0, 0.25)
            .unwrap()
            .with_dose_schedule(doses.clone()),
        Err(SimulationError::ScheduleChangeOffStepGrid { day: 20.3 })
    );
    assert!(
        SimulationSettings::adaptive(100.0, 1.0)
            .unwrap()
            .with_dose_schedule(doses)
            .is_ok()
    );
    assert_eq!(
        DoseSchedule::new(&[(5.0, 1.0), (5.0, 2.0)]),
        Err(SimulationError::InvalidSchedule)
    );
    assert_eq!(
        DoseSchedule::new(&[(5.0, -1.0)]),
        Err(SimulationError::InvalidSchedule)
    );
}

#[test]
fn a_dose_campaign_reports_no_final_size_and_no_endemic_prevalence() {
    let sirs = SirsParameters {
        beta_per_day: 0.3,
        gamma_per_day: 0.1,
        omega_per_day: 0.05,
        mu_per_day: 0.0,
    };
    let settings = with_doses(SimulationSettings::new(100.0, 0.25).unwrap(), &[(0.0, 5.0)]);
    let run = simulate_sirs(sirs, SIR0, settings.clone()).unwrap();
    assert_eq!(run.metrics.endemic_prevalence, None);
    let run = simulate_sir(
        SirParameters {
            beta_per_day: 0.3,
            gamma_per_day: 0.1,
            mu_per_day: 0.0,
        },
        SIR0,
        settings,
    )
    .unwrap();
    assert_eq!(run.metrics.final_size_fraction, None);
}
