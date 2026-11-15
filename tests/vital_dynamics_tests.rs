//! Births and deaths at one rate, `mu_per_day`: births enter the susceptible
//! compartment at `mu * N` and every compartment loses `mu` times its size,
//! so the population stays constant.

use episim_core::{
    SeirParameters, SeirState, SeirsParameters, SimulationError, SimulationSettings, SirParameters,
    SirState, SirsParameters, VaccinationSchedule, simulate_seir, simulate_seirs, simulate_sir,
    simulate_sirs,
};

const N: f64 = 1000.0;

/// `R0 = 0.5 / 0.125 = 4`, endemic `I*/N = 0.025 * 0.75 / 0.125 = 0.15`.
const SIR: SirParameters = SirParameters {
    beta_per_day: 0.5,
    gamma_per_day: 0.1,
    mu_per_day: 0.025,
};
const SIR_R0: f64 = 4.0;
const SIR_ENDEMIC: f64 = 0.15;
const SIR_SUSCEPTIBLE: f64 = 0.25;

/// `R0 = 0.6 * 0.2 / (0.25 * 0.15) = 3.2`.
const SEIR: SeirParameters = SeirParameters {
    beta_per_day: 0.6,
    sigma_per_day: 0.2,
    gamma_per_day: 0.1,
    mu_per_day: 0.05,
};
const SEIR_R0: f64 = 3.2;
const SEIR_ENDEMIC: f64 = 0.6875 / 3.75;
const SEIR_SUSCEPTIBLE: f64 = 0.3125;

/// `R0 = 4`, endemic `I*/N = 0.075 * 0.75 / 0.175`.
const SIRS: SirsParameters = SirsParameters {
    beta_per_day: 0.5,
    gamma_per_day: 0.1,
    omega_per_day: 0.05,
    mu_per_day: 0.025,
};
const SIRS_R0: f64 = 4.0;
const SIRS_ENDEMIC: f64 = 0.05625 / 0.175;
const SIRS_SUSCEPTIBLE: f64 = 0.25;

/// `R0 = 3.2`, endemic `I*/N = 0.6875 / 2.75 = 0.25`.
const SEIRS: SeirsParameters = SeirsParameters {
    beta_per_day: 0.6,
    sigma_per_day: 0.2,
    gamma_per_day: 0.1,
    omega_per_day: 0.05,
    mu_per_day: 0.05,
};
const SEIRS_R0: f64 = 3.2;
const SEIRS_ENDEMIC: f64 = 0.25;
const SEIRS_SUSCEPTIBLE: f64 = 0.3125;

const SIR0: SirState = SirState {
    susceptible: 990.0,
    infected: 10.0,
    recovered: 0.0,
};

const SEIR0: SeirState = SeirState {
    susceptible: 990.0,
    exposed: 0.0,
    infected: 10.0,
    recovered: 0.0,
};

fn settings(duration_days: f64) -> SimulationSettings {
    SimulationSettings::new(duration_days, 0.25).unwrap()
}

fn sir_state(susceptible: f64, infected: f64) -> SirState {
    SirState {
        susceptible: N * susceptible,
        infected: N * infected,
        recovered: N * (1.0 - susceptible - infected),
    }
}

/// An SEIR state from fractions; at equilibrium `E* = (gamma + mu) / sigma * I*`.
fn seir_state(susceptible: f64, exposed: f64, infected: f64) -> SeirState {
    SeirState {
        susceptible: N * susceptible,
        exposed: N * exposed,
        infected: N * infected,
        recovered: N * (1.0 - susceptible - exposed - infected),
    }
}

fn close(actual: f64, expected: f64, tolerance: f64) -> bool {
    (actual - expected).abs() <= tolerance
}

#[test]
fn vital_r0_counts_deaths() {
    let r0 = |metrics: episim_core::EpidemicMetrics| metrics.basic_reproduction_number;
    let sir = simulate_sir(SIR, SIR0, settings(10.0)).unwrap();
    let seir = simulate_seir(SEIR, SEIR0, settings(10.0)).unwrap();
    let sirs = simulate_sirs(SIRS, SIR0, settings(10.0)).unwrap();
    let seirs = simulate_seirs(SEIRS, SEIR0, settings(10.0)).unwrap();
    assert!(close(r0(sir.metrics), SIR_R0, 1e-12));
    assert!(close(r0(seir.metrics), SEIR_R0, 1e-12));
    assert!(close(r0(sirs.metrics), SIRS_R0, 1e-12));
    assert!(close(r0(seirs.metrics), SEIRS_R0, 1e-12));
}

#[test]
fn vital_effective_reproduction_number_uses_the_same_r0() {
    let sir_all = sir_state(1.0, 0.0);
    let seir_all = seir_state(1.0, 0.0, 0.0);
    let effective = [
        SIR.effective_reproduction_number(&sir_all).unwrap(),
        SEIR.effective_reproduction_number(&seir_all).unwrap(),
        SIRS.effective_reproduction_number(&sir_all).unwrap(),
        SEIRS.effective_reproduction_number(&seir_all).unwrap(),
    ];
    for (actual, expected) in effective
        .into_iter()
        .zip([SIR_R0, SEIR_R0, SIRS_R0, SEIRS_R0])
    {
        assert!(
            close(actual, expected, 1e-12),
            "{actual} against {expected}"
        );
    }
}

#[test]
fn vital_sir_without_transmission_follows_the_exact_solution() {
    let parameters = SirParameters {
        beta_per_day: 0.0,
        gamma_per_day: 0.1,
        mu_per_day: 0.02,
    };
    let result = simulate_sir(parameters, SIR0, settings(100.0)).unwrap();
    for observation in &result.trajectory {
        let time = observation.time_days;
        // dS/dt = mu * (N - S) and dI/dt = -(gamma + mu) * I.
        let susceptible = N - (N - SIR0.susceptible) * (-0.02 * time).exp();
        let infected = SIR0.infected * (-0.12 * time).exp();
        assert!(close(observation.state.susceptible, susceptible, 1e-6));
        assert!(close(observation.state.infected, infected, 1e-6));
        // A birth is not an infection.
        assert_eq!(observation.cumulative_infections, 0.0);
    }
}

#[test]
fn vital_runs_converge_to_the_endemic_equilibrium() {
    let sir = simulate_sir(SIR, SIR0, settings(3000.0)).unwrap();
    let last = sir.trajectory.last().unwrap().state;
    assert!(close(last.infected / N, SIR_ENDEMIC, 1e-6), "{last:?}");
    assert!(close(last.susceptible / N, SIR_SUSCEPTIBLE, 1e-6));

    let seir = simulate_seir(SEIR, SEIR0, settings(3000.0)).unwrap();
    let last = seir.trajectory.last().unwrap().state;
    assert!(close(last.infected / N, SEIR_ENDEMIC, 1e-6), "{last:?}");
    assert!(close(last.susceptible / N, SEIR_SUSCEPTIBLE, 1e-6));

    let sirs = simulate_sirs(SIRS, SIR0, settings(3000.0)).unwrap();
    let last = sirs.trajectory.last().unwrap().state;
    assert!(close(last.infected / N, SIRS_ENDEMIC, 1e-6), "{last:?}");
    assert!(close(last.susceptible / N, SIRS_SUSCEPTIBLE, 1e-6));

    let seirs = simulate_seirs(SEIRS, SEIR0, settings(3000.0)).unwrap();
    let last = seirs.trajectory.last().unwrap().state;
    assert!(close(last.infected / N, SEIRS_ENDEMIC, 1e-6), "{last:?}");
    assert!(close(last.susceptible / N, SEIRS_SUSCEPTIBLE, 1e-6));
}

#[test]
fn vital_endemic_prevalence_reports_the_equilibrium() {
    let prevalence = [
        simulate_sir(SIR, SIR0, settings(10.0)).unwrap().metrics,
        simulate_seir(SEIR, SEIR0, settings(10.0)).unwrap().metrics,
        simulate_sirs(SIRS, SIR0, settings(10.0)).unwrap().metrics,
        simulate_seirs(SEIRS, SEIR0, settings(10.0))
            .unwrap()
            .metrics,
    ]
    .map(|metrics| metrics.endemic_prevalence);
    for (actual, expected) in
        prevalence
            .into_iter()
            .zip([SIR_ENDEMIC, SEIR_ENDEMIC, SIRS_ENDEMIC, SEIRS_ENDEMIC])
    {
        let actual = actual.expect("an endemic prevalence with births and deaths");
        assert!(
            close(actual, expected, 1e-12),
            "{actual} against {expected}"
        );
    }
}

/// Pins the sign and the destination of every births-and-deaths term: a run
/// that starts at the equilibrium stays there.
#[test]
fn vital_equilibrium_is_a_fixed_point() {
    let tolerance = 1e-9 * N;

    let start = sir_state(SIR_SUSCEPTIBLE, SIR_ENDEMIC);
    let end = simulate_sir(SIR, start, settings(100.0)).unwrap();
    let end = end.trajectory.last().unwrap().state;
    assert!(close(end.susceptible, start.susceptible, tolerance));
    assert!(close(end.infected, start.infected, tolerance));
    assert!(close(end.recovered, start.recovered, tolerance));

    let start = sir_state(SIRS_SUSCEPTIBLE, SIRS_ENDEMIC);
    let end = simulate_sirs(SIRS, start, settings(100.0)).unwrap();
    let end = end.trajectory.last().unwrap().state;
    assert!(close(end.susceptible, start.susceptible, tolerance));
    assert!(close(end.infected, start.infected, tolerance));
    assert!(close(end.recovered, start.recovered, tolerance));

    let start = seir_state(SEIR_SUSCEPTIBLE, 0.75 * SEIR_ENDEMIC, SEIR_ENDEMIC);
    let end = simulate_seir(SEIR, start, settings(100.0)).unwrap();
    let end = end.trajectory.last().unwrap().state;
    assert!(close(end.susceptible, start.susceptible, tolerance));
    assert!(close(end.exposed, start.exposed, tolerance));
    assert!(close(end.infected, start.infected, tolerance));
    assert!(close(end.recovered, start.recovered, tolerance));

    let start = seir_state(SEIRS_SUSCEPTIBLE, 0.75 * SEIRS_ENDEMIC, SEIRS_ENDEMIC);
    let end = simulate_seirs(SEIRS, start, settings(100.0)).unwrap();
    let end = end.trajectory.last().unwrap().state;
    assert!(close(end.susceptible, start.susceptible, tolerance));
    assert!(close(end.exposed, start.exposed, tolerance));
    assert!(close(end.infected, start.infected, tolerance));
    assert!(close(end.recovered, start.recovered, tolerance));
}

#[test]
fn vital_endemic_level_accounts_for_vaccination() {
    // I*/N = (mu * (1 - 1/R0) - nu / R0) / (gamma + mu)
    //      = (0.025 * 0.75 - 0.01 / 4) / 0.125.
    let expected = 0.13;
    let schedule = VaccinationSchedule::new(&[(0.0, 0.01)]).unwrap();
    let settings = settings(3000.0)
        .with_vaccination_schedule(schedule)
        .unwrap();
    let result = simulate_sir(SIR, SIR0, settings).unwrap();
    let last = result.trajectory.last().unwrap().state;
    assert!(close(last.infected / N, expected, 1e-6), "{last:?}");
    let prevalence = result.metrics.endemic_prevalence.unwrap();
    assert!(close(prevalence, expected, 1e-12), "{prevalence}");
}

#[test]
fn vital_metrics_switch_from_final_size_to_endemic_prevalence() {
    let closed_sir = SirParameters {
        mu_per_day: 0.0,
        ..SIR
    };
    let closed_seir = SeirParameters {
        mu_per_day: 0.0,
        ..SEIR
    };
    let closed = [
        simulate_sir(closed_sir, SIR0, settings(10.0))
            .unwrap()
            .metrics,
        simulate_seir(closed_seir, SEIR0, settings(10.0))
            .unwrap()
            .metrics,
    ];
    for metrics in closed {
        assert!(metrics.final_size_fraction.is_some());
        assert_eq!(metrics.endemic_prevalence, None);
    }
    let open = [
        simulate_sir(SIR, SIR0, settings(10.0)).unwrap().metrics,
        simulate_seir(SEIR, SEIR0, settings(10.0)).unwrap().metrics,
    ];
    for metrics in open {
        assert_eq!(metrics.final_size_fraction, None);
        assert!(metrics.endemic_prevalence.is_some());
    }
}

#[test]
fn vital_invalid_rate_is_rejected() {
    let invalid = |error: SimulationError| {
        matches!(
            error,
            SimulationError::InvalidParameter { name: "mu_per_day" }
        )
    };
    for mu_per_day in [-1.0, f64::NAN, f64::INFINITY] {
        let sir = SirParameters { mu_per_day, ..SIR };
        let seir = SeirParameters { mu_per_day, ..SEIR };
        let sirs = SirsParameters { mu_per_day, ..SIRS };
        let seirs = SeirsParameters {
            mu_per_day,
            ..SEIRS
        };
        assert!(invalid(
            simulate_sir(sir, SIR0, settings(10.0)).unwrap_err()
        ));
        assert!(invalid(
            simulate_seir(seir, SEIR0, settings(10.0)).unwrap_err()
        ));
        assert!(invalid(
            simulate_sirs(sirs, SIR0, settings(10.0)).unwrap_err()
        ));
        assert!(invalid(
            simulate_seirs(seirs, SEIR0, settings(10.0)).unwrap_err()
        ));
    }
}

#[test]
fn vital_stability_limit_counts_the_rate() {
    let coarse = SimulationSettings::new(10.0, 2.0).unwrap();
    let parameters = SirParameters {
        beta_per_day: 0.5,
        gamma_per_day: 0.1,
        mu_per_day: 0.3,
    };
    // beta + gamma + 2 * mu = 1.2 per day, and 1.2 * 2 exceeds the limit of 2.
    match simulate_sir(parameters, SIR0, coarse.clone()) {
        Err(SimulationError::TimeStepTooLarge { max_step_days }) => {
            assert!(close(max_step_days, 2.0 / 1.2, 1e-12), "{max_step_days}");
        }
        other => panic!("expected TimeStepTooLarge, got {other:?}"),
    }
    let closed = SirParameters {
        mu_per_day: 0.0,
        ..parameters
    };
    assert!(simulate_sir(closed, SIR0, coarse).is_ok());
}

#[test]
fn vital_adaptive_solver_agrees_with_a_fine_fixed_step() {
    let adaptive = SimulationSettings::adaptive(200.0, 1.0).unwrap();
    let fixed = SimulationSettings::new(200.0, 1.0 / 64.0)
        .unwrap()
        .with_record_every(64)
        .unwrap();
    let adaptive = simulate_sir(SIR, SIR0, adaptive).unwrap();
    let fixed = simulate_sir(SIR, SIR0, fixed).unwrap();
    assert_eq!(adaptive.trajectory.len(), fixed.trajectory.len());
    for (a, f) in adaptive.trajectory.iter().zip(&fixed.trajectory) {
        assert!(close(a.time_days, f.time_days, 1e-9));
        assert!(close(a.state.susceptible, f.state.susceptible, 1e-2));
        assert!(close(a.state.infected, f.state.infected, 1e-2));
        assert!(close(a.state.recovered, f.state.recovered, 1e-2));
    }
}

#[test]
fn vital_population_is_conserved() {
    let result = simulate_seirs(SEIRS, SEIR0, settings(3000.0)).unwrap();
    assert!(result.diagnostics.maximum_relative_population_drift <= 1e-9);
    let last = result.trajectory.last().unwrap().state;
    let total = last.susceptible + last.exposed + last.infected + last.recovered;
    assert!(close(total, N, 1e-6));
}
