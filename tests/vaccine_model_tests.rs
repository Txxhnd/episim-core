use episim_core::{
    Observation, SeirParameters, SeirState, SeirsParameters, SeirsvParameters, SeirvParameters,
    SeirvState, SimulationError, SimulationResult, SimulationSettings, SirParameters, SirState,
    SirsParameters, SirsvParameters, SirvParameters, SirvState, VaccinationSchedule, simulate_seir,
    simulate_seirs, simulate_seirsv, simulate_seirv, simulate_sir, simulate_sirs, simulate_sirsv,
    simulate_sirv,
};

const SIRV0: SirvState = SirvState {
    susceptible: 990.0,
    infected: 10.0,
    recovered: 0.0,
    vaccinated: 0.0,
};

const SIR0: SirState = SirState {
    susceptible: 990.0,
    infected: 10.0,
    recovered: 0.0,
};

const SEIRV0: SeirvState = SeirvState {
    susceptible: 980.0,
    exposed: 10.0,
    infected: 10.0,
    recovered: 0.0,
    vaccinated: 0.0,
};

const SEIR0: SeirState = SeirState {
    susceptible: 980.0,
    exposed: 10.0,
    infected: 10.0,
    recovered: 0.0,
};

fn campaign() -> VaccinationSchedule {
    VaccinationSchedule::new(&[(10.0, 0.02), (60.0, 0.0)]).unwrap()
}

fn fixed() -> SimulationSettings {
    SimulationSettings::new(160.0, 0.25)
        .unwrap()
        .with_vaccination_schedule(campaign())
        .unwrap()
}

fn tight() -> SimulationSettings {
    SimulationSettings::adaptive(160.0, 1.0)
        .unwrap()
        .with_tolerances(1e-12, 1e-15)
        .unwrap()
        .with_max_steps(10_000_000)
        .unwrap()
        .with_vaccination_schedule(campaign())
        .unwrap()
}

/// Largest difference between a vaccine-model run and an existing-model run,
/// with `V` added to `R`, over every record; also compares the counts.
fn compare<A, B>(
    run: &SimulationResult<A>,
    reference: &SimulationResult<B>,
    ours: fn(&Observation<A>) -> Vec<f64>,
    theirs: fn(&Observation<B>) -> Vec<f64>,
) -> f64 {
    assert_eq!(run.trajectory.len(), reference.trajectory.len());
    run.trajectory
        .iter()
        .zip(&reference.trajectory)
        .flat_map(|(a, b)| {
            assert_eq!(a.time_days, b.time_days);
            let (mut x, mut y) = (ours(a), theirs(b));
            x.extend([a.cumulative_infections, a.cumulative_vaccinations]);
            y.extend([b.cumulative_infections, b.cumulative_vaccinations]);
            x.into_iter()
                .zip(y)
                .map(|(p, q)| (p - q).abs())
                .collect::<Vec<_>>()
        })
        .fold(0.0, f64::max)
}

fn sirv_merged(o: &Observation<SirvState>) -> Vec<f64> {
    let s = o.state;
    vec![s.susceptible, s.infected, s.recovered + s.vaccinated]
}

fn sir_entries(o: &Observation<SirState>) -> Vec<f64> {
    let s = o.state;
    vec![s.susceptible, s.infected, s.recovered]
}

fn seirv_merged(o: &Observation<SeirvState>) -> Vec<f64> {
    let s = o.state;
    vec![
        s.susceptible,
        s.exposed,
        s.infected,
        s.recovered + s.vaccinated,
    ]
}

fn seir_entries(o: &Observation<SeirState>) -> Vec<f64> {
    let s = o.state;
    vec![s.susceptible, s.exposed, s.infected, s.recovered]
}

/// With an efficacy of 1 and vaccine protection that does not wane (or
/// wanes as infection immunity does), V is the vaccinated part of R: each
/// vaccine model is the existing model with vaccination.
#[test]
fn full_efficacy_reproduces_the_existing_vaccination() {
    for mu in [0.0, 0.001] {
        for (settings, limit) in [(fixed(), 1e-9), (tight(), 1e-7)] {
            let sirv = SirvParameters {
                beta_per_day: 0.3,
                gamma_per_day: 0.1,
                mu_per_day: mu,
                vaccine_efficacy: 1.0,
                vaccine_waning_per_day: 0.0,
                birth_vaccination_coverage: 0.0,
            };
            let sir = SirParameters {
                beta_per_day: 0.3,
                gamma_per_day: 0.1,
                mu_per_day: mu,
            };
            let difference = compare(
                &simulate_sirv(sirv, SIRV0, settings.clone()).unwrap(),
                &simulate_sir(sir, SIR0, settings.clone()).unwrap(),
                sirv_merged,
                sir_entries,
            );
            assert!(difference <= limit, "SIRV mu {mu}: {difference}");

            let sirsv = SirsvParameters {
                beta_per_day: 0.3,
                gamma_per_day: 0.1,
                omega_per_day: 0.01,
                mu_per_day: mu,
                vaccine_efficacy: 1.0,
                vaccine_waning_per_day: 0.01,
                birth_vaccination_coverage: 0.0,
            };
            let sirs = SirsParameters {
                beta_per_day: 0.3,
                gamma_per_day: 0.1,
                omega_per_day: 0.01,
                mu_per_day: mu,
            };
            let difference = compare(
                &simulate_sirsv(sirsv, SIRV0, settings.clone()).unwrap(),
                &simulate_sirs(sirs, SIR0, settings.clone()).unwrap(),
                sirv_merged,
                sir_entries,
            );
            assert!(difference <= limit, "SIRSV mu {mu}: {difference}");

            let seirv = SeirvParameters {
                beta_per_day: 0.5,
                sigma_per_day: 0.2,
                gamma_per_day: 0.1,
                mu_per_day: mu,
                vaccine_efficacy: 1.0,
                vaccine_waning_per_day: 0.0,
                birth_vaccination_coverage: 0.0,
            };
            let seir = SeirParameters {
                beta_per_day: 0.5,
                sigma_per_day: 0.2,
                gamma_per_day: 0.1,
                mu_per_day: mu,
            };
            let difference = compare(
                &simulate_seirv(seirv, SEIRV0, settings.clone()).unwrap(),
                &simulate_seir(seir, SEIR0, settings.clone()).unwrap(),
                seirv_merged,
                seir_entries,
            );
            assert!(difference <= limit, "SEIRV mu {mu}: {difference}");

            let seirsv = SeirsvParameters {
                beta_per_day: 0.5,
                sigma_per_day: 0.2,
                gamma_per_day: 0.1,
                omega_per_day: 0.01,
                mu_per_day: mu,
                vaccine_efficacy: 1.0,
                vaccine_waning_per_day: 0.01,
                birth_vaccination_coverage: 0.0,
            };
            let seirs = SeirsParameters {
                beta_per_day: 0.5,
                sigma_per_day: 0.2,
                gamma_per_day: 0.1,
                omega_per_day: 0.01,
                mu_per_day: mu,
            };
            let difference = compare(
                &simulate_seirsv(seirsv, SEIRV0, settings.clone()).unwrap(),
                &simulate_seirs(seirs, SEIR0, settings.clone()).unwrap(),
                seirv_merged,
                seir_entries,
            );
            assert!(difference <= limit, "SEIRSV mu {mu}: {difference}");
        }
    }
}

/// With an efficacy of 0 the vaccinated are as susceptible as before, so
/// `S + V` follows an unvaccinated run's `S`, whatever the rates.
#[test]
fn zero_efficacy_changes_nothing_but_the_labels() {
    let schedule = VaccinationSchedule::new(&[(10.0, 0.05), (60.0, 0.0)]).unwrap();
    for waning in [0.0, 0.05] {
        let sirv = SirvParameters {
            beta_per_day: 0.3,
            gamma_per_day: 0.1,
            mu_per_day: 0.0,
            vaccine_efficacy: 0.0,
            vaccine_waning_per_day: waning,
            birth_vaccination_coverage: 0.0,
        };
        let vaccinated = simulate_sirv(
            sirv,
            SIRV0,
            SimulationSettings::new(160.0, 0.25)
                .unwrap()
                .with_vaccination_schedule(schedule.clone())
                .unwrap(),
        )
        .unwrap();
        let plain = simulate_sir(
            SirParameters {
                beta_per_day: 0.3,
                gamma_per_day: 0.1,
                mu_per_day: 0.0,
            },
            SIR0,
            SimulationSettings::new(160.0, 0.25).unwrap(),
        )
        .unwrap();
        for (a, b) in vaccinated.trajectory.iter().zip(&plain.trajectory) {
            for (x, y) in [
                (
                    a.state.susceptible + a.state.vaccinated,
                    b.state.susceptible,
                ),
                (a.state.infected, b.state.infected),
                (a.state.recovered, b.state.recovered),
                (a.cumulative_infections, b.cumulative_infections),
            ] {
                assert!((x - y).abs() < 1e-9, "waning {waning}: {x} against {y}");
            }
        }
    }
}

/// The endemic prevalence of the waning vaccine models is the root of a
/// quadratic (see `docs/mathematical_models.md`); it must be where a long
/// run settles.
#[test]
fn endemic_prevalence_matches_a_long_run() {
    let long = |nu: f64| {
        SimulationSettings::adaptive(40_000.0, 100.0)
            .unwrap()
            .with_tolerances(1e-10, 1e-15)
            .unwrap()
            .with_vaccination_schedule(VaccinationSchedule::new(&[(0.0, nu)]).unwrap())
            .unwrap()
    };
    let check = |metric: Option<f64>, last: f64, case: &str| {
        let metric = metric.unwrap();
        assert!(
            (metric - last).abs() < 1e-8,
            "{case}: {metric} against {last}"
        );
    };
    for (efficacy, waning, nu) in [
        (0.6, 0.01, 0.005),
        (0.9, 0.002, 0.01),
        (0.0, 0.05, 0.02),
        (1.0, 0.01, 0.005),
    ] {
        let run = simulate_sirsv(
            SirsvParameters {
                beta_per_day: 0.5,
                gamma_per_day: 0.1,
                omega_per_day: 0.01,
                mu_per_day: 0.0,
                vaccine_efficacy: efficacy,
                vaccine_waning_per_day: waning,
                birth_vaccination_coverage: 0.0,
            },
            SIRV0,
            long(nu),
        )
        .unwrap();
        let last = run.trajectory.last().unwrap().state.infected / 1000.0;
        check(run.metrics.endemic_prevalence, last, "SIRSV");
    }
    for (efficacy, waning, nu) in [(0.6, 0.01, 0.005), (0.95, 0.001, 0.002)] {
        let run = simulate_seirsv(
            SeirsvParameters {
                beta_per_day: 0.5,
                sigma_per_day: 0.2,
                gamma_per_day: 0.1,
                omega_per_day: 0.01,
                mu_per_day: 0.0,
                vaccine_efficacy: efficacy,
                vaccine_waning_per_day: waning,
                birth_vaccination_coverage: 0.0,
            },
            SEIRV0,
            long(nu),
        )
        .unwrap();
        let last = run.trajectory.last().unwrap().state.infected / 1000.0;
        check(run.metrics.endemic_prevalence, last, "SEIRSV");
    }
    // With births and deaths, SIRV and SEIRV have an endemic level too. They
    // approach it slowly: the oscillations around it decay over decades, so
    // these runs are ten times longer.
    let long = |nu: f64| {
        SimulationSettings::adaptive(400_000.0, 1000.0)
            .unwrap()
            .with_tolerances(1e-10, 1e-15)
            .unwrap()
            .with_vaccination_schedule(VaccinationSchedule::new(&[(0.0, nu)]).unwrap())
            .unwrap()
    };
    let mu = 1.0 / (50.0 * 365.0);
    let run = simulate_sirv(
        SirvParameters {
            beta_per_day: 0.5,
            gamma_per_day: 0.1,
            mu_per_day: mu,
            vaccine_efficacy: 0.9,
            vaccine_waning_per_day: 1.0 / 3650.0,
            birth_vaccination_coverage: 0.0,
        },
        SIRV0,
        long(0.0002),
    )
    .unwrap();
    let last = run.trajectory.last().unwrap().state.infected / 1000.0;
    check(run.metrics.endemic_prevalence, last, "SIRV with births");
    let run = simulate_seirv(
        SeirvParameters {
            beta_per_day: 0.5,
            sigma_per_day: 0.2,
            gamma_per_day: 0.1,
            mu_per_day: mu,
            vaccine_efficacy: 0.9,
            vaccine_waning_per_day: 1.0 / 3650.0,
            birth_vaccination_coverage: 0.0,
        },
        SEIRV0,
        long(0.0002),
    )
    .unwrap();
    let last = run.trajectory.last().unwrap().state.infected / 1000.0;
    check(run.metrics.endemic_prevalence, last, "SEIRV with births");

    // With full efficacy and vaccine protection waning as fast as immunity,
    // SIRSV's metric is 0.3.0's SIRS metric with vaccination.
    let settings = || {
        SimulationSettings::new(10.0, 1.0)
            .unwrap()
            .with_vaccination_schedule(VaccinationSchedule::new(&[(0.0, 0.005)]).unwrap())
            .unwrap()
    };
    let ours = simulate_sirsv(
        SirsvParameters {
            beta_per_day: 0.5,
            gamma_per_day: 0.1,
            omega_per_day: 0.01,
            mu_per_day: 0.0,
            vaccine_efficacy: 1.0,
            vaccine_waning_per_day: 0.01,
            birth_vaccination_coverage: 0.0,
        },
        SIRV0,
        settings(),
    )
    .unwrap()
    .metrics
    .endemic_prevalence
    .unwrap();
    let theirs = simulate_sirs(
        SirsParameters {
            beta_per_day: 0.5,
            gamma_per_day: 0.1,
            omega_per_day: 0.01,
            mu_per_day: 0.0,
        },
        SIR0,
        settings(),
    )
    .unwrap()
    .metrics
    .endemic_prevalence
    .unwrap();
    assert!((ours - theirs).abs() < 1e-12, "{ours} against {theirs}");
}

#[test]
fn effective_reproduction_number_counts_the_vaccinated_at_their_susceptibility() {
    let parameters = SirvParameters {
        beta_per_day: 0.3,
        gamma_per_day: 0.1,
        mu_per_day: 0.0,
        vaccine_efficacy: 0.8,
        vaccine_waning_per_day: 0.0,
        birth_vaccination_coverage: 0.0,
    };
    let state = SirvState {
        susceptible: 200.0,
        infected: 10.0,
        recovered: 290.0,
        vaccinated: 500.0,
    };
    // R0 = 3; effective susceptibles 200 + 0.2 * 500 = 300 of 1000.
    let r = parameters.effective_reproduction_number(&state).unwrap();
    assert!((r - 0.9).abs() < 1e-12, "{r}");
    // Below 1 the infected decline; with fewer vaccinated (above 1) they grow.
    let next = |state: SirvState| {
        simulate_sirv(
            parameters,
            state,
            SimulationSettings::new(1.0, 0.25).unwrap(),
        )
        .unwrap()
        .trajectory
        .last()
        .unwrap()
        .state
        .infected
    };
    assert!(next(state) < 10.0);
    let fewer = SirvState {
        susceptible: 500.0,
        vaccinated: 200.0,
        ..state
    };
    assert!(parameters.effective_reproduction_number(&fewer).unwrap() > 1.0);
    assert!(next(fewer) > 10.0);
}

#[test]
fn vaccine_models_reject_invalid_inputs() {
    let valid = SirvParameters {
        beta_per_day: 0.3,
        gamma_per_day: 0.1,
        mu_per_day: 0.0,
        vaccine_efficacy: 0.8,
        vaccine_waning_per_day: 0.0,
        birth_vaccination_coverage: 0.0,
    };
    let settings = SimulationSettings::new(10.0, 0.25).unwrap();
    for efficacy in [-0.1, 1.1, f64::NAN] {
        assert_eq!(
            simulate_sirv(
                SirvParameters {
                    vaccine_efficacy: efficacy,
                    ..valid
                },
                SIRV0,
                settings.clone()
            ),
            Err(SimulationError::InvalidParameter {
                name: "vaccine_efficacy"
            })
        );
    }
    assert_eq!(
        simulate_sirv(
            SirvParameters {
                vaccine_waning_per_day: -0.1,
                birth_vaccination_coverage: 0.0,
                ..valid
            },
            SIRV0,
            settings.clone()
        ),
        Err(SimulationError::InvalidParameter {
            name: "vaccine_waning_per_day"
        })
    );
    assert_eq!(
        simulate_sirv(
            valid,
            SirvState {
                vaccinated: -1.0,
                ..SIRV0
            },
            settings.clone()
        ),
        Err(SimulationError::InvalidInitialState {
            compartment: "vaccinated"
        })
    );
    assert_eq!(
        simulate_seirsv(
            SeirsvParameters {
                beta_per_day: 0.3,
                sigma_per_day: 0.2,
                gamma_per_day: 0.1,
                omega_per_day: -0.01,
                mu_per_day: 0.0,
                vaccine_efficacy: 0.8,
                vaccine_waning_per_day: 0.0,
                birth_vaccination_coverage: 0.0,
            },
            SEIRV0,
            settings
        ),
        Err(SimulationError::InvalidParameter {
            name: "omega_per_day"
        })
    );
}

#[test]
fn final_size_is_reported_only_when_the_vaccine_plays_no_part() {
    let parameters = SirvParameters {
        beta_per_day: 0.3,
        gamma_per_day: 0.1,
        mu_per_day: 0.0,
        vaccine_efficacy: 0.8,
        vaccine_waning_per_day: 0.0,
        birth_vaccination_coverage: 0.0,
    };
    let settings = SimulationSettings::new(160.0, 0.25).unwrap();
    let ours = simulate_sirv(parameters, SIRV0, settings.clone())
        .unwrap()
        .metrics
        .final_size_fraction;
    let theirs = simulate_sir(
        SirParameters {
            beta_per_day: 0.3,
            gamma_per_day: 0.1,
            mu_per_day: 0.0,
        },
        SIR0,
        settings.clone(),
    )
    .unwrap()
    .metrics
    .final_size_fraction;
    assert!(ours.is_some());
    assert_eq!(ours, theirs);
    let with_vaccinated = SirvState {
        susceptible: 890.0,
        vaccinated: 100.0,
        ..SIRV0
    };
    assert_eq!(
        simulate_sirv(parameters, with_vaccinated, settings)
            .unwrap()
            .metrics
            .final_size_fraction,
        None
    );
}

const MU: f64 = 1.0 / (50.0 * 365.0);

fn sirv_at_birth(coverage: f64, efficacy: f64, waning: f64) -> SirvParameters {
    SirvParameters {
        beta_per_day: 0.5,
        gamma_per_day: 0.1,
        mu_per_day: MU,
        vaccine_efficacy: efficacy,
        vaccine_waning_per_day: waning,
        birth_vaccination_coverage: coverage,
    }
}

fn very_long() -> SimulationSettings {
    SimulationSettings::adaptive(400_000.0, 1000.0)
        .unwrap()
        .with_tolerances(1e-10, 1e-15)
        .unwrap()
}

/// With a fraction of births vaccinated, the endemic prevalence (found by
/// bisection) is where a long run settles.
#[test]
fn birth_vaccination_endemic_prevalence_matches_a_long_run() {
    for coverage in [0.3, 0.7] {
        for waning in [0.0, 1.0 / 3650.0] {
            let run =
                simulate_sirv(sirv_at_birth(coverage, 0.9, waning), SIRV0, very_long()).unwrap();
            let metric = run.metrics.endemic_prevalence.unwrap();
            let last = run.trajectory.last().unwrap().state.infected / 1000.0;
            assert!(
                (metric - last).abs() < 1e-8,
                "SIRV p {coverage} waning {waning}: {metric} against {last}"
            );
            let seirv = SeirvParameters {
                beta_per_day: 0.5,
                sigma_per_day: 0.2,
                gamma_per_day: 0.1,
                mu_per_day: MU,
                vaccine_efficacy: 0.9,
                vaccine_waning_per_day: waning,
                birth_vaccination_coverage: coverage,
            };
            let run = simulate_seirv(seirv, SEIRV0, very_long()).unwrap();
            let metric = run.metrics.endemic_prevalence.unwrap();
            let last = run.trajectory.last().unwrap().state.infected / 1000.0;
            assert!(
                (metric - last).abs() < 1e-8,
                "SEIRV p {coverage} waning {waning}: {metric} against {last}"
            );
        }
    }
}

/// Without waning and without a campaign, the infection cannot invade when
/// coverage times efficacy exceeds 1 - 1/R0; with waning that threshold
/// overstates protection, and the vaccinated reproduction number shows it.
#[test]
fn birth_vaccination_eliminates_or_not() {
    let settings = || SimulationSettings::adaptive(20.0 * 365.0, 1.0).unwrap();
    let start = |parameters: SirvParameters| {
        let v = parameters.birth_vaccination_coverage;
        SirvState {
            susceptible: 1000.0 * (1.0 - v) - 10.0,
            infected: 10.0,
            recovered: 0.0,
            vaccinated: 1000.0 * v,
        }
    };
    // R0 = 0.5 / (0.1 + mu), about 5.
    let high = sirv_at_birth(0.95, 0.9, 0.0);
    let run = simulate_sirv(high, start(high), settings()).unwrap();
    let r = run.metrics.vaccinated_reproduction_number.unwrap();
    assert!(r < 1.0, "{r}");
    assert!(run.trajectory.last().unwrap().state.infected < 10.0);
    let low = sirv_at_birth(0.5, 0.9, 0.0);
    let r = simulate_sirv(low, start(low), settings())
        .unwrap()
        .metrics
        .vaccinated_reproduction_number
        .unwrap();
    assert!(r > 1.0, "{r}");
    let waning = sirv_at_birth(0.95, 0.9, 1.0 / 365.0);
    let run = simulate_sirv(waning, start(waning), settings()).unwrap();
    let r0 = run.metrics.basic_reproduction_number;
    let r = run.metrics.vaccinated_reproduction_number.unwrap();
    assert!(
        r > r0 * (1.0 - 0.9 * 0.95),
        "{r} against {}",
        r0 * (1.0 - 0.9 * 0.95)
    );
}

#[test]
fn birth_vaccination_coverage_is_validated() {
    for coverage in [-0.1, 1.1, f64::NAN] {
        assert_eq!(
            simulate_sirv(
                sirv_at_birth(coverage, 0.9, 0.0),
                SIRV0,
                SimulationSettings::new(10.0, 0.25).unwrap()
            ),
            Err(SimulationError::InvalidParameter {
                name: "birth_vaccination_coverage"
            })
        );
    }
}

/// Doses at birth count as vaccinations, even without a schedule.
#[test]
fn doses_at_birth_are_counted() {
    let parameters = SirvParameters {
        beta_per_day: 0.0,
        gamma_per_day: 0.1,
        mu_per_day: 0.01,
        vaccine_efficacy: 0.9,
        vaccine_waning_per_day: 0.0,
        birth_vaccination_coverage: 0.5,
    };
    let state = SirvState {
        susceptible: 1000.0,
        infected: 0.0,
        recovered: 0.0,
        vaccinated: 0.0,
    };
    for settings in [
        SimulationSettings::new(100.0, 0.25).unwrap(),
        SimulationSettings::adaptive(100.0, 1.0).unwrap(),
    ] {
        let run = simulate_sirv(parameters, state, settings).unwrap();
        let expected = 0.5 * 0.01 * 1000.0 * 100.0;
        let counted = run.metrics.cumulative_vaccinations;
        assert!(
            ((counted - expected) / expected).abs() < 1e-9,
            "{counted} against {expected}"
        );
    }
}
