//! Baseline workloads: SIR and SEIR at 10,000, 100,000, and 1,000,000
//! integration steps. Run with `cargo bench`.
//!
//! The groups `adaptive_sir` and `adaptive_seirs` compare the adaptive solver
//! with fixed-step RK4 on two runs recorded daily. Before timing, each prints
//! the largest error of every case against RK4 at 1/1024 day, so that every
//! timing has its accuracy next to it; compare cases of similar error only.
//! Run them alone with `cargo bench --bench simulation_bench -- adaptive`.

use std::hint::black_box;

use criterion::{BenchmarkId, Criterion, criterion_group, criterion_main};
use episim_core::{
    Observation, SeirParameters, SeirState, SeirsParameters, SimulationError, SimulationResult,
    SimulationSettings, SirParameters, SirState, simulate_seir, simulate_seirs, simulate_sir,
};

/// (integration steps, timestep in days). Each timestep is a power of two,
/// so the duration is exact and the step count unambiguous, and each run
/// covers 120 to 200 simulated days, so every size exercises an active
/// outbreak. Stretching the horizon instead would mostly measure arithmetic on
/// subnormal values long after the outbreak has ended.
const WORKLOADS: [(usize, f64); 3] = [
    (10_000, 1.0 / 64.0),
    (100_000, 1.0 / 512.0),
    (1_000_000, 1.0 / 8192.0),
];

fn settings(steps: usize, step_days: f64) -> SimulationSettings {
    SimulationSettings::new(steps as f64 * step_days, step_days).unwrap()
}

fn bench_sir(criterion: &mut Criterion) {
    let parameters = SirParameters {
        beta_per_day: 0.3,
        gamma_per_day: 0.1,
        mu_per_day: 0.0,
    };
    let initial = SirState {
        susceptible: 990.0,
        infected: 10.0,
        recovered: 0.0,
    };
    let mut group = criterion.benchmark_group("sir");
    group.sample_size(10);
    for (steps, step_days) in WORKLOADS {
        let settings = settings(steps, step_days);
        let result = simulate_sir(parameters, initial, settings.clone()).unwrap();
        assert_eq!(result.diagnostics.steps_executed, steps);
        group.bench_function(BenchmarkId::from_parameter(steps), |bencher| {
            bencher
                .iter(|| simulate_sir(black_box(parameters), black_box(initial), settings.clone()))
        });
    }
    group.finish();
}

fn bench_seir(criterion: &mut Criterion) {
    let parameters = SeirParameters {
        beta_per_day: 0.5,
        sigma_per_day: 0.2,
        gamma_per_day: 0.1,
        mu_per_day: 0.0,
    };
    let initial = SeirState {
        susceptible: 980.0,
        exposed: 10.0,
        infected: 10.0,
        recovered: 0.0,
    };
    let mut group = criterion.benchmark_group("seir");
    group.sample_size(10);
    for (steps, step_days) in WORKLOADS {
        let settings = settings(steps, step_days);
        let result = simulate_seir(parameters, initial, settings.clone()).unwrap();
        assert_eq!(result.diagnostics.steps_executed, steps);
        group.bench_function(BenchmarkId::from_parameter(steps), |bencher| {
            bencher
                .iter(|| simulate_seir(black_box(parameters), black_box(initial), settings.clone()))
        });
    }
    group.finish();
}

/// The five cases of an accuracy comparison over `duration_days`, recorded
/// daily: RK4 at three steps and the adaptive solver at two tolerances.
fn accuracy_cases(duration_days: f64) -> Vec<(&'static str, SimulationSettings)> {
    let rk4 = |step_days: f64| {
        SimulationSettings::new(duration_days, step_days)
            .unwrap()
            .with_record_every((1.0 / step_days) as usize)
            .unwrap()
    };
    let adaptive = SimulationSettings::adaptive(duration_days, 1.0).unwrap();
    vec![
        ("rk4_step_1", rk4(1.0)),
        ("rk4_step_0.5", rk4(0.5)),
        ("rk4_step_0.25", rk4(0.25)),
        ("adaptive_default", adaptive.clone()),
        (
            "adaptive_tight",
            adaptive.with_tolerances(1e-8, 1e-15).unwrap(),
        ),
    ]
}

/// RK4 at 1/1024 day, recorded daily: the reference the errors are measured
/// against.
fn reference_settings(duration_days: f64) -> SimulationSettings {
    SimulationSettings::new(duration_days, 1.0 / 1024.0)
        .unwrap()
        .with_record_every(1024)
        .unwrap()
        .with_max_steps(2_000_000)
        .unwrap()
}

/// Prints each case's largest error in people against the reference, with
/// its step counts, and then times it.
fn bench_accuracy<P: Copy, S: Copy, const K: usize>(
    criterion: &mut Criterion,
    group_name: &str,
    duration_days: f64,
    simulate: fn(P, S, SimulationSettings) -> Result<SimulationResult<S>, SimulationError>,
    parameters: P,
    initial: S,
    entries: fn(&Observation<S>) -> [f64; K],
) {
    let reference = simulate(parameters, initial, reference_settings(duration_days)).unwrap();
    let mut group = criterion.benchmark_group(group_name);
    group.sample_size(10);
    for (name, settings) in accuracy_cases(duration_days) {
        let result = simulate(parameters, initial, settings.clone()).unwrap();
        assert_eq!(result.trajectory.len(), reference.trajectory.len());
        let error = result
            .trajectory
            .iter()
            .zip(&reference.trajectory)
            .flat_map(|(a, b)| {
                let (a, b) = (entries(a), entries(b));
                (0..K).map(move |entry| (a[entry] - b[entry]).abs())
            })
            .fold(0.0, f64::max);
        eprintln!(
            "{group_name}/{name}: largest error {error:.2e} people, {} accepted steps, {} rejected",
            result.diagnostics.steps_executed, result.diagnostics.rejected_steps
        );
        group.bench_function(name, |bencher| {
            bencher.iter(|| simulate(black_box(parameters), black_box(initial), settings.clone()))
        });
    }
    group.finish();
}

fn bench_adaptive_sir(criterion: &mut Criterion) {
    let parameters = SirParameters {
        beta_per_day: 0.3,
        gamma_per_day: 0.1,
        mu_per_day: 0.0,
    };
    let initial = SirState {
        susceptible: 990.0,
        infected: 10.0,
        recovered: 0.0,
    };
    bench_accuracy(
        criterion,
        "adaptive_sir",
        160.0,
        simulate_sir,
        parameters,
        initial,
        |observation| {
            let state = observation.state;
            [
                state.susceptible,
                state.infected,
                state.recovered,
                observation.cumulative_infections,
            ]
        },
    );
}

/// Over 1,000 days the infection settles, the error would allow long steps,
/// and the adaptive solver's step cap is what limits them.
fn bench_adaptive_seirs(criterion: &mut Criterion) {
    let parameters = SeirsParameters {
        beta_per_day: 0.5,
        sigma_per_day: 0.2,
        gamma_per_day: 0.1,
        omega_per_day: 0.01,
        mu_per_day: 0.0,
    };
    let initial = SeirState {
        susceptible: 980.0,
        exposed: 10.0,
        infected: 10.0,
        recovered: 0.0,
    };
    bench_accuracy(
        criterion,
        "adaptive_seirs",
        1000.0,
        simulate_seirs,
        parameters,
        initial,
        |observation| {
            let state = observation.state;
            [
                state.susceptible,
                state.exposed,
                state.infected,
                state.recovered,
                observation.cumulative_infections,
            ]
        },
    );
}

criterion_group!(
    benches,
    bench_sir,
    bench_seir,
    bench_adaptive_sir,
    bench_adaptive_seirs
);
criterion_main!(benches);
