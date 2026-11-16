//! A bit-level snapshot of a fixed set of runs, for proving that a change
//! leaves results untouched. It asserts nothing: run it before and after the
//! change and compare the two outputs.
//!
//! ```sh
//! cargo test --release --test snapshot_tests -- --ignored --nocapture --test-threads 1 > before.txt
//! # ... make the change ...
//! cargo test --release --test snapshot_tests -- --ignored --nocapture --test-threads 1 > after.txt
//! diff before.txt after.txt
//! ```
//!
//! Every recorded value, metric and diagnostic is printed as the hexadecimal
//! bit pattern of its `f64` (counts in decimal), one per line, prefixed by
//! the case name.

use episim_core::{
    EpidemicMetrics, Observation, SeirParameters, SeirState, SeirsParameters, SeirsvParameters,
    SeirvParameters, SeirvState, SimulationError, SimulationResult, SimulationSettings,
    SirParameters, SirState, SirsParameters, SirsvParameters, SirvParameters, SirvState,
    SisParameters, SisState, TransmissionSchedule, VaccinationSchedule, simulate_seir,
    simulate_seirs, simulate_seirsv, simulate_seirv, simulate_sir, simulate_sirs, simulate_sirsv,
    simulate_sirv, simulate_sis,
};

fn bits(value: f64) -> String {
    format!("{:016x}", value.to_bits())
}

fn option(value: Option<f64>) -> String {
    value.map_or_else(|| "none".to_string(), bits)
}

fn print_metrics(case: &str, metrics: &EpidemicMetrics) {
    println!("{case} r0 {}", bits(metrics.basic_reproduction_number));
    println!("{case} herd {}", option(metrics.herd_immunity_threshold));
    println!("{case} peak {}", bits(metrics.peak_infectious));
    println!(
        "{case} peak-time {}",
        bits(metrics.peak_infectious_time_days)
    );
    println!(
        "{case} infections {}",
        bits(metrics.cumulative_infections_since_start)
    );
    println!(
        "{case} incidence {}",
        bits(metrics.cumulative_incidence_fraction)
    );
    println!("{case} final-size {}", option(metrics.final_size_fraction));
    println!("{case} endemic {}", option(metrics.endemic_prevalence));
    println!(
        "{case} vaccinations {}",
        bits(metrics.cumulative_vaccinations)
    );
}

fn print<S>(
    case: &str,
    result: Result<SimulationResult<S>, SimulationError>,
    entries: fn(&S) -> Vec<f64>,
) {
    let result = match result {
        Ok(result) => result,
        Err(error) => {
            println!("{case} error {error:?}");
            return;
        }
    };
    for (index, observation) in result.trajectory.iter().enumerate() {
        let Observation {
            time_days,
            cumulative_infections,
            cumulative_vaccinations,
            ..
        } = *observation;
        let values: Vec<String> = [time_days, cumulative_infections, cumulative_vaccinations]
            .into_iter()
            .chain(entries(&observation.state))
            .map(bits)
            .collect();
        println!("{case} {index} {}", values.join(" "));
    }
    print_metrics(case, &result.metrics);
    let d = result.diagnostics;
    println!(
        "{case} diagnostics {} {} {} {} {}",
        d.steps_executed,
        d.rejected_steps,
        bits(d.maximum_absolute_population_drift),
        bits(d.maximum_relative_population_drift),
        d.tolerated_negative_value_count
    );
}

fn sir_entries(s: &SirState) -> Vec<f64> {
    vec![s.susceptible, s.infected, s.recovered]
}

fn seir_entries(s: &SeirState) -> Vec<f64> {
    vec![s.susceptible, s.exposed, s.infected, s.recovered]
}

fn sirv_entries(s: &SirvState) -> Vec<f64> {
    vec![s.susceptible, s.infected, s.recovered, s.vaccinated]
}

fn seirv_entries(s: &SeirvState) -> Vec<f64> {
    vec![
        s.susceptible,
        s.exposed,
        s.infected,
        s.recovered,
        s.vaccinated,
    ]
}

fn sis_entries(s: &SisState) -> Vec<f64> {
    vec![s.susceptible, s.infected]
}

/// The settings of each case: (name, settings, vaccinates).
fn settings_cases() -> Vec<(&'static str, SimulationSettings, bool)> {
    let lockdown = TransmissionSchedule::new(&[(20.5, 0.4), (50.5, 1.0)]).unwrap();
    let campaign = VaccinationSchedule::new(&[(10.5, 0.02)]).unwrap();
    let adaptive = SimulationSettings::adaptive(160.0, 1.0).unwrap();
    vec![
        (
            "fixed",
            SimulationSettings::new(160.0, 0.25).unwrap(),
            false,
        ),
        ("adaptive", adaptive.clone(), false),
        (
            "adaptive-lockdown",
            adaptive
                .clone()
                .with_transmission_schedule(lockdown)
                .unwrap(),
            false,
        ),
        (
            "adaptive-vaccination",
            adaptive.with_vaccination_schedule(campaign).unwrap(),
            true,
        ),
    ]
}

#[test]
#[ignore = "prints a snapshot; run with --release -- --ignored --nocapture"]
fn print_snapshot() {
    let sir0 = SirState {
        susceptible: 990.0,
        infected: 10.0,
        recovered: 0.0,
    };
    let seir0 = SeirState {
        susceptible: 980.0,
        exposed: 10.0,
        infected: 10.0,
        recovered: 0.0,
    };
    let sis0 = SisState {
        susceptible: 990.0,
        infected: 10.0,
    };
    for (name, settings, vaccinates) in settings_cases() {
        for mu in [0.0, 0.001] {
            print(
                &format!("sir-mu{mu}-{name}"),
                simulate_sir(
                    SirParameters {
                        beta_per_day: 0.3,
                        gamma_per_day: 0.1,
                        mu_per_day: mu,
                    },
                    sir0,
                    settings.clone(),
                ),
                sir_entries,
            );
        }
        print(
            &format!("seir-{name}"),
            simulate_seir(
                SeirParameters {
                    beta_per_day: 0.5,
                    sigma_per_day: 0.2,
                    gamma_per_day: 0.1,
                    mu_per_day: 0.0,
                },
                seir0,
                settings.clone(),
            ),
            seir_entries,
        );
        print(
            &format!("sirs-{name}"),
            simulate_sirs(
                SirsParameters {
                    beta_per_day: 0.5,
                    gamma_per_day: 0.1,
                    omega_per_day: 0.01,
                    mu_per_day: 0.0,
                },
                sir0,
                settings.clone(),
            ),
            sir_entries,
        );
        print(
            &format!("seirs-{name}"),
            simulate_seirs(
                SeirsParameters {
                    beta_per_day: 0.5,
                    sigma_per_day: 0.2,
                    gamma_per_day: 0.1,
                    omega_per_day: 0.01,
                    mu_per_day: 0.0,
                },
                seir0,
                settings.clone(),
            ),
            seir_entries,
        );
        // SIS has no immune compartment and rejects vaccination.
        if !vaccinates {
            print(
                &format!("sis-{name}"),
                simulate_sis(
                    SisParameters {
                        beta_per_day: 0.5,
                        gamma_per_day: 0.1,
                    },
                    sis0,
                    settings.clone(),
                ),
                sis_entries,
            );
        }
    }
    // The vaccine models, with births and a vaccination schedule.
    let campaign = VaccinationSchedule::new(&[(10.5, 0.02)]).unwrap();
    let vaccine_settings = [
        (
            "fixed",
            SimulationSettings::new(160.0, 0.25)
                .unwrap()
                .with_vaccination_schedule(VaccinationSchedule::new(&[(10.0, 0.02)]).unwrap())
                .unwrap(),
        ),
        (
            "adaptive",
            SimulationSettings::adaptive(160.0, 1.0)
                .unwrap()
                .with_vaccination_schedule(campaign)
                .unwrap(),
        ),
    ];
    let sirv0 = SirvState {
        susceptible: 990.0,
        infected: 10.0,
        recovered: 0.0,
        vaccinated: 0.0,
    };
    let seirv0 = SeirvState {
        susceptible: 980.0,
        exposed: 10.0,
        infected: 10.0,
        recovered: 0.0,
        vaccinated: 0.0,
    };
    for (name, settings) in vaccine_settings {
        print(
            &format!("sirv-{name}"),
            simulate_sirv(
                SirvParameters {
                    beta_per_day: 0.3,
                    gamma_per_day: 0.1,
                    mu_per_day: 0.001,
                    vaccine_efficacy: 0.8,
                    vaccine_waning_per_day: 0.01,
                    birth_vaccination_coverage: 0.0,
                },
                sirv0,
                settings.clone(),
            ),
            sirv_entries,
        );
        print(
            &format!("sirsv-{name}"),
            simulate_sirsv(
                SirsvParameters {
                    beta_per_day: 0.5,
                    gamma_per_day: 0.1,
                    omega_per_day: 0.01,
                    mu_per_day: 0.001,
                    vaccine_efficacy: 0.8,
                    vaccine_waning_per_day: 0.01,
                    birth_vaccination_coverage: 0.0,
                },
                sirv0,
                settings.clone(),
            ),
            sirv_entries,
        );
        print(
            &format!("seirv-{name}"),
            simulate_seirv(
                SeirvParameters {
                    beta_per_day: 0.5,
                    sigma_per_day: 0.2,
                    gamma_per_day: 0.1,
                    mu_per_day: 0.001,
                    vaccine_efficacy: 0.8,
                    vaccine_waning_per_day: 0.01,
                    birth_vaccination_coverage: 0.0,
                },
                seirv0,
                settings.clone(),
            ),
            seirv_entries,
        );
        print(
            &format!("seirsv-{name}"),
            simulate_seirsv(
                SeirsvParameters {
                    beta_per_day: 0.5,
                    sigma_per_day: 0.2,
                    gamma_per_day: 0.1,
                    omega_per_day: 0.01,
                    mu_per_day: 0.001,
                    vaccine_efficacy: 0.8,
                    vaccine_waning_per_day: 0.01,
                    birth_vaccination_coverage: 0.0,
                },
                seirv0,
                settings.clone(),
            ),
            seirv_entries,
        );
    }
}
