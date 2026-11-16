//! The adaptive solver for grouped models: the Dormand–Prince 5(4) step of
//! `solver::dp54` and the driver of `simulation::adaptive`, on slices whose
//! length is known only at run time. The coefficients, the controller and
//! its constants, the step cap, the stops at schedule changes and the dense
//! output are those of the array versions; nothing is allocated per step.

use crate::error::SimulationError;
use crate::result::SimulationDiagnostics;
use crate::settings::{AdaptiveStep, SimulationSettings};

const SAFETY: f64 = 0.9;
const SMALLEST_FACTOR: f64 = 0.2;
const LARGEST_FACTOR: f64 = 5.0;

const C: [f64; 5] = [1.0 / 5.0, 3.0 / 10.0, 4.0 / 5.0, 8.0 / 9.0, 1.0];
const A: [&[f64]; 5] = [
    &[1.0 / 5.0],
    &[3.0 / 40.0, 9.0 / 40.0],
    &[44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0],
    &[
        19372.0 / 6561.0,
        -25360.0 / 2187.0,
        64448.0 / 6561.0,
        -212.0 / 729.0,
    ],
    &[
        9017.0 / 3168.0,
        -355.0 / 33.0,
        46732.0 / 5247.0,
        49.0 / 176.0,
        -5103.0 / 18656.0,
    ],
];
const B: [f64; 6] = [
    35.0 / 384.0,
    0.0,
    500.0 / 1113.0,
    125.0 / 192.0,
    -2187.0 / 6784.0,
    11.0 / 84.0,
];
const E: [f64; 7] = [
    71.0 / 57600.0,
    0.0,
    -71.0 / 16695.0,
    71.0 / 1920.0,
    -17253.0 / 339200.0,
    22.0 / 525.0,
    -1.0 / 40.0,
];
const D: [f64; 7] = [
    -12715105075.0 / 11282082432.0,
    0.0,
    87487479700.0 / 32700410799.0,
    -10690763975.0 / 1880347072.0,
    701980252875.0 / 199316789632.0,
    -1453857185.0 / 822651844.0,
    69997945.0 / 29380423.0,
];

/// A slope function of a stage: `(time, values, slope)`.
type StageSlope<'a> = &'a dyn Fn(f64, &[f64], &mut [f64]);
/// The driver's derivative: `(time, multiplier, vaccination_rate, values, slope)`.
pub(crate) type GroupedSlope<'a> = &'a dyn Fn(f64, f64, f64, &[f64], &mut [f64]);

/// The buffers of one Dormand–Prince step, allocated once per run.
pub(crate) struct Workspace {
    /// Stage slopes k1 to k7; k1 is the slope at the step's start.
    k: [Vec<f64>; 7],
    input: Vec<f64>,
    /// Fifth-order solution at the end of the trial step.
    pub(crate) next: Vec<f64>,
    error: Vec<f64>,
    dense: [Vec<f64>; 5],
}

impl Workspace {
    pub(crate) fn new(length: usize) -> Self {
        let zeros = || vec![0.0; length];
        Self {
            k: std::array::from_fn(|_| zeros()),
            input: zeros(),
            next: zeros(),
            error: zeros(),
            dense: std::array::from_fn(|_| zeros()),
        }
    }

    /// The state at fraction `theta` of the last step, to fourth order.
    fn interpolate(&self, theta: f64, out: &mut [f64]) {
        let rest = 1.0 - theta;
        let [r1, r2, r3, r4, r5] = &self.dense;
        for (i, value) in out.iter_mut().enumerate() {
            *value = r1[i] + theta * (r2[i] + rest * (r3[i] + theta * (r4[i] + rest * r5[i])));
        }
    }
}

fn finite(stage: &'static str, values: &[f64]) -> Result<(), SimulationError> {
    if values.iter().all(|value| value.is_finite()) {
        Ok(())
    } else {
        Err(SimulationError::NonFiniteIntermediate { stage })
    }
}

/// One Dormand–Prince step of `step` from `(time, state)`, with the start
/// slope in `ws.k[0]`. Fills `ws.next`, the error, the end slope `ws.k[6]`
/// and the dense output.
fn dp54_step_slice(
    time: f64,
    state: &[f64],
    step: f64,
    ws: &mut Workspace,
    derivative: StageSlope<'_>,
) -> Result<(), SimulationError> {
    const NAMES: [&str; 6] = ["k2", "k3", "k4", "k5", "k6", "final"];
    if !step.is_finite() {
        return Err(SimulationError::InvalidTimeStep);
    }
    finite("k1", &ws.k[0])?;
    let n = state.len();
    for stage in 0..5 {
        for i in 0..n {
            let sum: f64 = A[stage]
                .iter()
                .enumerate()
                .map(|(s, w)| w * ws.k[s][i])
                .sum();
            ws.input[i] = state[i] + step * sum;
        }
        finite(NAMES[stage], &ws.input)?;
        let (before, after) = ws.k.split_at_mut(stage + 1);
        let _ = before;
        derivative(time + C[stage] * step, &ws.input, &mut after[0]);
        finite(NAMES[stage], &after[0])?;
    }
    for i in 0..n {
        let sum: f64 = B.iter().enumerate().map(|(s, w)| w * ws.k[s][i]).sum();
        ws.next[i] = state[i] + step * sum;
    }
    finite("final", &ws.next)?;
    let (before, after) = ws.k.split_at_mut(6);
    let _ = before;
    derivative(time + step, &ws.next, &mut after[0]);
    finite("k7", &ws.k[6])?;
    for i in 0..n {
        let weighted = |weights: &[f64; 7]| {
            step * weights
                .iter()
                .enumerate()
                .map(|(s, w)| w * ws.k[s][i])
                .sum::<f64>()
        };
        ws.error[i] = weighted(&E);
        let difference = ws.next[i] - state[i];
        let bend = step * ws.k[0][i] - difference;
        ws.dense[0][i] = state[i];
        ws.dense[1][i] = difference;
        ws.dense[2][i] = bend;
        ws.dense[3][i] = difference - step * ws.k[6][i] - bend;
        ws.dense[4][i] = weighted(&D);
    }
    Ok(())
}

/// A completed grouped run.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct GroupedOutput {
    pub(crate) times: Vec<f64>,
    pub(crate) states: Vec<Vec<f64>>,
    pub(crate) diagnostics: SimulationDiagnostics,
}

/// The checks of `simulation::driver::check_state`, per group: no
/// non-finite value, none below `-64 eps max(N_i, 1)`, and a relative drift
/// of each group's population of at most 1e-9. The diagnostics' drifts are
/// the largest over groups.
pub(crate) fn check_groups(
    values: &[f64],
    compartments: usize,
    names: &[&'static str],
    populations: &[f64],
    diagnostics: &mut SimulationDiagnostics,
) -> Result<(), SimulationError> {
    let g = populations.len();
    for (i, &population) in populations.iter().enumerate() {
        let tolerance = 64.0 * f64::EPSILON * population.max(1.0);
        let mut sum = 0.0;
        for (c, &compartment) in names.iter().enumerate().take(compartments) {
            let value = values[c * g + i];
            if !value.is_finite() {
                return Err(SimulationError::NonFiniteNumericalState { compartment });
            }
            if value < -tolerance {
                return Err(SimulationError::NegativeCompartment { compartment });
            }
            if value < 0.0 {
                diagnostics.tolerated_negative_value_count += 1;
            }
            sum += value;
        }
        let absolute = (sum - population).abs();
        let relative = absolute / population;
        if !relative.is_finite() || relative > 1e-9 {
            return Err(SimulationError::PopulationConservationViolation);
        }
        diagnostics.maximum_absolute_population_drift =
            diagnostics.maximum_absolute_population_drift.max(absolute);
        diagnostics.maximum_relative_population_drift =
            diagnostics.maximum_relative_population_drift.max(relative);
    }
    Ok(())
}

/// Integrates a grouped model adaptively from `initial` (compartments,
/// then each group's cumulative infections and vaccinations), recording the
/// initial state, the state at every recording interval and the final state.
///
/// `derivative(time, multiplier, vaccination_rate, values, slope)` receives
/// the stage time and the schedules' values for the segment, as in
/// `run_adaptive`. The error norm covers the compartments and the
/// cumulative infections, not the vaccinations, as in `run_adaptive`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn run_grouped_adaptive(
    initial: &[f64],
    compartments: usize,
    names: &[&'static str],
    populations: &[f64],
    settings: &SimulationSettings,
    adaptive: AdaptiveStep,
    max_step_days: f64,
    derivative: GroupedSlope<'_>,
) -> Result<GroupedOutput, SimulationError> {
    let g = populations.len();
    let length = initial.len();
    assert_eq!(
        length,
        (compartments + 2) * g,
        "compartments, then two counts"
    );
    let controlled = (compartments + 1) * g;
    let duration = settings.duration_days();
    let interval = adaptive.record_interval_days;
    let relative = adaptive.relative_tolerance;
    let population: f64 = populations.iter().sum();
    let absolute = adaptive.absolute_tolerance_fraction * population;
    let max_steps = settings.max_steps();
    let intervals = (duration / interval * (1.0 - 4.0 * f64::EPSILON))
        .ceil()
        .max(1.0);
    if !intervals.is_finite() || intervals > max_steps as f64 {
        return Err(SimulationError::StepLimitExceeded);
    }
    let intervals = intervals as usize;
    let record_time = |index: usize| {
        if index == intervals {
            duration
        } else {
            index as f64 * interval
        }
    };
    let mut times = Vec::new();
    let mut states = Vec::new();
    times
        .try_reserve_exact(intervals + 1)
        .map_err(|_| SimulationError::AllocationFailure)?;
    states
        .try_reserve_exact(intervals + 1)
        .map_err(|_| SimulationError::AllocationFailure)?;
    let mut diagnostics = SimulationDiagnostics {
        steps_executed: 0,
        rejected_steps: 0,
        maximum_absolute_population_drift: 0.0,
        maximum_relative_population_drift: 0.0,
        tolerated_negative_value_count: 0,
        vaccination_depletions: 0,
        first_vaccination_depletion_day: None,
    };
    let scale = |i: usize, before: &[f64], after: &[f64]| {
        absolute + relative * before[i].abs().max(after[i].abs())
    };
    let root_mean_square = |entry: &dyn Fn(usize) -> f64| {
        ((0..controlled).map(|i| entry(i).powi(2)).sum::<f64>() / controlled as f64).sqrt()
    };

    let mut state = initial.to_vec();
    let mut ws = Workspace::new(length);
    let mut probe = vec![0.0; length];
    let mut probe_slope = vec![0.0; length];
    let mut values = vec![0.0; length];
    let mut time = 0.0;
    check_groups(&state, compartments, names, populations, &mut diagnostics)?;
    times.push(time);
    states.push(state.clone());
    let mut next_record = 1;

    let mut stops = settings.change_days_in_run();
    stops.push(duration);
    let mut step_size = 0.0;
    let mut rejected_last = false;
    for (segment, &stop) in stops.iter().enumerate() {
        let multiplier = settings.multiplier_at(time);
        let vaccination_rate = settings.vaccination_rate_at(time);
        let slope_at = |t: f64, values: &[f64], slope: &mut [f64]| {
            derivative(t, multiplier, vaccination_rate, values, slope)
        };
        // Evaluated afresh at every stop, as in `run_adaptive`.
        slope_at(time, &state, &mut ws.k[0]);
        if segment == 0 {
            // Hairer's rule for a first step, as in `run_adaptive`.
            let size = root_mean_square(&|i| state[i] / scale(i, &state, &state));
            let speed = root_mean_square(&|i| ws.k[0][i] / scale(i, &state, &state));
            let guess = if size < 1e-5 || speed < 1e-5 {
                1e-6
            } else {
                0.01 * size / speed
            }
            .min(max_step_days)
            .min(stop);
            for i in 0..length {
                probe[i] = state[i] + guess * ws.k[0][i];
            }
            slope_at(guess, &probe, &mut probe_slope);
            let curvature =
                root_mean_square(&|i| (probe_slope[i] - ws.k[0][i]) / scale(i, &state, &state))
                    / guess;
            let steepest = speed.max(curvature);
            let refined = if steepest <= 1e-15 {
                (guess * 1e-3).max(1e-6)
            } else {
                (0.01 / steepest).powf(0.2)
            };
            step_size = (100.0 * guess).min(refined).min(max_step_days);
        }

        while time < stop {
            if diagnostics.steps_executed + diagnostics.rejected_steps >= max_steps {
                return Err(SimulationError::StepLimitExceeded);
            }
            step_size = step_size.min(max_step_days);
            let remaining = stop - time;
            let step = if remaining <= step_size {
                remaining
            } else if remaining < 2.0 * step_size {
                remaining / 2.0
            } else {
                step_size
            };
            if time + step == time {
                return Err(SimulationError::TimeStepTooSmall);
            }
            dp54_step_slice(time, &state, step, &mut ws, &slope_at)?;
            let error = root_mean_square(&|i| ws.error[i] / scale(i, &state, &ws.next));
            let factor = if error == 0.0 {
                LARGEST_FACTOR
            } else {
                (SAFETY * error.powf(-0.2)).clamp(SMALLEST_FACTOR, LARGEST_FACTOR)
            };
            if error.is_nan() || error > 1.0 {
                diagnostics.rejected_steps += 1;
                step_size = step * factor.min(1.0);
                rejected_last = true;
                continue;
            }

            diagnostics.steps_executed += 1;
            let landed = step == remaining;
            let end = if landed { stop } else { time + step };
            check_groups(&ws.next, compartments, names, populations, &mut diagnostics)?;
            while next_record <= intervals && record_time(next_record) <= end {
                let at = record_time(next_record);
                if at == end {
                    values.copy_from_slice(&ws.next);
                } else {
                    ws.interpolate((at - time) / step, &mut values);
                    check_groups(&values, compartments, names, populations, &mut diagnostics)?;
                }
                times.push(at);
                states.push(values.clone());
                next_record += 1;
            }

            let proposed = if rejected_last {
                step * factor.min(1.0)
            } else {
                step * factor
            };
            step_size = if step < step_size && !rejected_last {
                proposed.max(step_size)
            } else {
                proposed
            };
            rejected_last = false;
            state.copy_from_slice(&ws.next);
            // First same as last: the end slope starts the next step.
            let [k1, .., k7] = &mut ws.k;
            std::mem::swap(k1, k7);
            time = end;
        }
    }
    Ok(GroupedOutput {
        times,
        states,
        diagnostics,
    })
}
