use episim_core::{
    SeasonalForcing, SeirParameters, SeirState, SeirsParameters, SimulationError,
    SimulationSettings, SirParameters, SirState, SirsParameters, SisParameters, SisState,
    TransmissionSchedule, VaccinationSchedule, estimate_sir_step_error, simulate_seir,
    simulate_seirs, simulate_sir, simulate_sirs, simulate_sis,
};

const SIR: SirParameters = SirParameters {
    beta_per_day: 0.5,
    gamma_per_day: 0.1,
    mu_per_day: 0.0,
};

const SIR0: SirState = SirState {
    susceptible: 990.0,
    infected: 10.0,
    recovered: 0.0,
};

const SIS: SisParameters = SisParameters {
    beta_per_day: 0.5,
    gamma_per_day: 0.1,
};

const SIS0: SisState = SisState {
    susceptible: 990.0,
    infected: 10.0,
};

fn forcing(amplitude: f64) -> SeasonalForcing {
    SeasonalForcing::new(amplitude, 365.0, 0.0).unwrap()
}

fn adaptive(duration_days: f64) -> SimulationSettings {
    SimulationSettings::adaptive(duration_days, 1.0).unwrap()
}

fn forced(settings: SimulationSettings, forcing: SeasonalForcing) -> SimulationSettings {
    settings.with_seasonal_forcing(forcing).unwrap()
}

fn tight(duration_days: f64, relative_tolerance: f64) -> SimulationSettings {
    adaptive(duration_days)
        .with_tolerances(relative_tolerance, 1e-15)
        .unwrap()
        .with_max_steps(10_000_000)
        .unwrap()
}

#[test]
fn seasonal_forcing_rejects_invalid_inputs() {
    let invalid = |name| Err(SimulationError::InvalidParameter { name });
    for amplitude in [-0.1, 1.000_000_1, f64::NAN, f64::INFINITY] {
        assert_eq!(
            SeasonalForcing::new(amplitude, 365.0, 0.0),
            invalid("amplitude"),
            "amplitude {amplitude}"
        );
    }
    for period_days in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            SeasonalForcing::new(0.3, period_days, 0.0),
            invalid("period_days"),
            "period {period_days}"
        );
    }
    for peak_day in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(
            SeasonalForcing::new(0.3, 365.0, peak_day),
            invalid("peak_day"),
            "peak day {peak_day}"
        );
    }
    let accepted = SeasonalForcing::new(1.0, 365.0, -20.0).unwrap();
    assert_eq!(
        (
            accepted.amplitude(),
            accepted.period_days(),
            accepted.peak_day()
        ),
        (1.0, 365.0, -20.0)
    );
    assert!(SeasonalForcing::new(0.0, 365.0, 0.0).is_ok());
}

#[test]
fn seasonal_forcing_multiplier_peaks_on_the_peak_day() {
    let forcing = SeasonalForcing::new(0.3, 365.0, 15.0).unwrap();
    assert_eq!(forcing.multiplier_at(15.0), 1.3);
    assert_eq!(forcing.multiplier_at(380.0), 1.3);
    assert!((forcing.multiplier_at(15.0 + 182.5) - 0.7).abs() < 1e-15);
}

#[test]
fn seasonal_forcing_needs_adaptive_settings() {
    assert_eq!(
        SimulationSettings::new(160.0, 0.25)
            .unwrap()
            .with_seasonal_forcing(forcing(0.3)),
        Err(SimulationError::SeasonalForcingNeedsAdaptiveStep)
    );
    let settings = forced(adaptive(160.0), forcing(0.3));
    assert_eq!(settings.seasonal_forcing(), Some(&forcing(0.3)));
    assert_eq!(adaptive(160.0).seasonal_forcing(), None);
}

/// Amplitude 0 gives exactly the unforced result, with and without
/// schedules, for every model.
#[test]
fn zero_amplitude_reproduces_unforced_runs_exactly() {
    let lockdown = TransmissionSchedule::new(&[(20.5, 0.4), (50.5, 1.0)]).unwrap();
    let campaign = VaccinationSchedule::new(&[(10.5, 0.02)]).unwrap();
    let mut cases = vec![
        (adaptive(200.0), true),
        (
            adaptive(200.0)
                .with_transmission_schedule(lockdown)
                .unwrap(),
            true,
        ),
        (SimulationSettings::adaptive(200.0, 0.7).unwrap(), true),
    ];
    cases.push((
        adaptive(200.0).with_vaccination_schedule(campaign).unwrap(),
        false,
    ));
    let zero = forcing(0.0);
    let seir = SeirParameters {
        beta_per_day: 0.5,
        sigma_per_day: 0.2,
        gamma_per_day: 0.1,
        mu_per_day: 0.001,
    };
    let seir0 = SeirState {
        susceptible: 980.0,
        exposed: 10.0,
        infected: 10.0,
        recovered: 0.0,
    };
    let sirs = SirsParameters {
        beta_per_day: 0.5,
        gamma_per_day: 0.1,
        omega_per_day: 0.01,
        mu_per_day: 0.0,
    };
    let seirs = SeirsParameters {
        beta_per_day: 0.5,
        sigma_per_day: 0.2,
        gamma_per_day: 0.1,
        omega_per_day: 0.01,
        mu_per_day: 0.0,
    };
    for (settings, with_sis) in cases {
        let with_zero = forced(settings.clone(), zero);
        assert_eq!(
            simulate_sir(SIR, SIR0, with_zero.clone()),
            simulate_sir(SIR, SIR0, settings.clone())
        );
        assert_eq!(
            simulate_seir(seir, seir0, with_zero.clone()),
            simulate_seir(seir, seir0, settings.clone())
        );
        assert_eq!(
            simulate_sirs(sirs, SIR0, with_zero.clone()),
            simulate_sirs(sirs, SIR0, settings.clone())
        );
        assert_eq!(
            simulate_seirs(seirs, seir0, with_zero.clone()),
            simulate_seirs(seirs, seir0, settings.clone())
        );
        if with_sis {
            assert_eq!(
                simulate_sis(SIS, SIS0, with_zero),
                simulate_sis(SIS, SIS0, settings)
            );
        }
    }
}

/// The forced SIS infected count at days 0, 1, ..., `days`, from the
/// Bernoulli substitution `u = N / I`, which solves
/// `du/dt = -(beta m - gamma) u + beta m`. `Phi`, the integral of
/// `beta m - gamma`, is closed-form for a sinusoid, and each day is
/// `u(t+1) = u(t) e^(Phi(t) - Phi(t+1)) + integral beta m(s) e^(Phi(s) - Phi(t+1)) ds`,
/// with only that integral left for quadrature (composite Simpson, 2048
/// panels a day). The design study (`design/027-seasonal-forcing.md`, Q6)
/// measured it against RK4 at 1/1024 day to about 1e-10 people.
fn forced_sis_exact(
    beta: f64,
    gamma: f64,
    infected: f64,
    amplitude: f64,
    period: f64,
    peak: f64,
    days: usize,
) -> Vec<f64> {
    let w = std::f64::consts::TAU / period;
    let m = |t: f64| 1.0 + amplitude * ((t - peak) * w).cos();
    let phi = |t: f64| {
        (beta - gamma) * t + beta * amplitude / w * (((t - peak) * w).sin() + (peak * w).sin())
    };
    let panels = 2048;
    let h = 1.0 / panels as f64;
    let mut u = 1000.0 / infected;
    let mut out = vec![infected];
    for day in 0..days {
        let (start, end) = (day as f64, day as f64 + 1.0);
        let phi_end = phi(end);
        let f = |s: f64| beta * m(s) * (phi(s) - phi_end).exp();
        let mut sum = f(start) + f(end);
        for k in 1..panels {
            let weight = if k % 2 == 1 { 4.0 } else { 2.0 };
            sum += weight * f(start + k as f64 * h);
        }
        u = u * (phi(start) - phi_end).exp() + sum * h / 3.0;
        out.push(1000.0 / u);
    }
    out
}

#[test]
fn forced_sis_matches_the_quadrature_reference() {
    for amplitude in [0.3, 1.0] {
        let exact = forced_sis_exact(0.5, 0.1, 10.0, amplitude, 365.0, 0.0, 730);
        let run = simulate_sis(SIS, SIS0, forced(tight(730.0, 1e-8), forcing(amplitude))).unwrap();
        assert_eq!(run.trajectory.len(), exact.len());
        let largest = run
            .trajectory
            .iter()
            .zip(&exact)
            .map(|(observation, &infected)| (observation.state.infected - infected).abs())
            .fold(0.0, f64::max);
        // The study measured 4.8e-6 people at amplitude 0.3.
        assert!(largest < 1e-4, "amplitude {amplitude}: {largest} people");
    }
}

#[test]
fn forcing_composes_with_a_transmission_schedule() {
    let lockdown = TransmissionSchedule::new(&[(30.5, 0.4), (90.5, 1.0)]).unwrap();
    let run = |relative_tolerance| {
        simulate_sir(
            SIR,
            SIR0,
            forced(
                tight(365.0, relative_tolerance)
                    .with_transmission_schedule(lockdown.clone())
                    .unwrap(),
                forcing(0.3),
            ),
        )
        .unwrap()
    };
    let (coarse, fine) = (run(1e-8), run(1e-10));
    let largest = coarse
        .trajectory
        .iter()
        .zip(&fine.trajectory)
        .map(|(a, b)| {
            [
                a.state.susceptible - b.state.susceptible,
                a.state.infected - b.state.infected,
                a.state.recovered - b.state.recovered,
                a.cumulative_infections - b.cumulative_infections,
            ]
            .into_iter()
            .map(f64::abs)
            .fold(0.0, f64::max)
        })
        .fold(0.0, f64::max);
    assert!(largest < 1e-3, "{largest} people");
    // The lockdown is applied: the forced run with it differs from the one
    // without it by far more than the two tolerances differ. (Not at the
    // peak, which comes before day 30 here, and by little: the epidemic is
    // nearly over when the lockdown starts.)
    let without = simulate_sir(SIR, SIR0, forced(tight(365.0, 1e-8), forcing(0.3))).unwrap();
    let effect = coarse
        .trajectory
        .iter()
        .zip(&without.trajectory)
        .map(|(a, b)| (a.state.infected - b.state.infected).abs())
        .fold(0.0, f64::max);
    assert!(
        effect > 100.0 * largest,
        "lockdown effect {effect} people, tolerance difference {largest}"
    );
}

#[test]
fn forced_runs_report_no_final_size_and_no_endemic_prevalence() {
    let unforced = simulate_sir(SIR, SIR0, adaptive(365.0)).unwrap();
    let run = simulate_sir(SIR, SIR0, forced(adaptive(365.0), forcing(0.3))).unwrap();
    assert!(unforced.metrics.final_size_fraction.is_some());
    assert_eq!(run.metrics.final_size_fraction, None);
    assert_eq!(
        run.metrics.basic_reproduction_number,
        unforced.metrics.basic_reproduction_number
    );
    assert_eq!(
        run.metrics.herd_immunity_threshold,
        unforced.metrics.herd_immunity_threshold
    );

    let sirs = SirsParameters {
        beta_per_day: 0.5,
        gamma_per_day: 0.1,
        omega_per_day: 0.01,
        mu_per_day: 0.0,
    };
    let unforced = simulate_sirs(sirs, SIR0, adaptive(365.0)).unwrap();
    let run = simulate_sirs(sirs, SIR0, forced(adaptive(365.0), forcing(0.3))).unwrap();
    assert!(unforced.metrics.endemic_prevalence.is_some());
    assert_eq!(run.metrics.endemic_prevalence, None);
    assert_eq!(
        run.metrics.basic_reproduction_number,
        unforced.metrics.basic_reproduction_number
    );

    let sis = simulate_sis(SIS, SIS0, forced(adaptive(365.0), forcing(0.3))).unwrap();
    assert_eq!(sis.metrics.endemic_prevalence, None);
}

#[test]
fn step_error_estimate_tracks_the_error_under_forcing() {
    let settings = forced(adaptive(730.0), forcing(0.3));
    let estimate = estimate_sir_step_error(SIR, SIR0, settings.clone()).unwrap();
    let run = simulate_sir(SIR, SIR0, settings).unwrap();
    let reference = simulate_sir(SIR, SIR0, forced(tight(730.0, 1e-12), forcing(0.3))).unwrap();
    let truth = run
        .trajectory
        .iter()
        .zip(&reference.trajectory)
        .map(|(a, b)| {
            [
                a.state.susceptible - b.state.susceptible,
                a.state.infected - b.state.infected,
                a.state.recovered - b.state.recovered,
                a.cumulative_infections - b.cumulative_infections,
            ]
            .into_iter()
            .map(f64::abs)
            .fold(0.0, f64::max)
        })
        .fold(0.0, f64::max);
    let ratio = estimate.max_absolute_error / truth;
    // The study measured 0.985.
    assert!((0.5..2.0).contains(&ratio), "estimate / truth {ratio}");
}
