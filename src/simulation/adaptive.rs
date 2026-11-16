use crate::error::SimulationError;
use crate::result::{Observation, SimulationDiagnostics};
use crate::settings::{AdaptiveStep, SimulationSettings};
use crate::simulation::driver::{
    SimulationOutput, check_state, depletion_step, reserve_trajectory,
};
use crate::solver::dp54::dp54_step;

/// A step grows or shrinks by this safety factor times the factor the error
/// estimate suggests, kept between the two limits below.
const SAFETY: f64 = 0.9;
const SMALLEST_FACTOR: f64 = 0.2;
const LARGEST_FACTOR: f64 = 5.0;

/// Integrates `derivative` from `initial` over the configured duration with
/// adaptive Dormand–Prince steps, recording the initial state, the state at
/// every recording interval, and the final state.
///
/// The derivative receives the stage time, the transmission multiplier, the
/// vaccination rate and the state. The multiplier and the rate are those of
/// the schedule segment the step lies in: the run stops exactly at every
/// schedule change, so no step crosses one. As in `run_simulation`, the
/// compartments come first, followed by the cumulative infection count and,
/// when `COUNTS` is 2, the cumulative vaccination count, recorded in each
/// [`Observation`] and not part of the population.
///
/// No step is longer than `max_step_days`. Error control alone would let the
/// step grow, once the epidemic has decayed, until the method sits at the edge
/// of its stability region, where small compartments change sign at the size
/// of the absolute tolerance; the cap is the fixed-step stability limit.
///
/// Every accepted state and every interpolated observation is checked against
/// `population` as in the fixed-step driver. Rejected trial steps are not:
/// they are discarded.
#[allow(clippy::too_many_arguments)]
pub(crate) fn run_adaptive<const N: usize, const COUNTS: usize, S, D, C>(
    initial: [f64; N],
    population: f64,
    settings: &SimulationSettings,
    adaptive: AdaptiveStep,
    max_step_days: f64,
    derivative: D,
    to_state: C,
    compartment_names: &[&'static str],
) -> Result<SimulationOutput<S>, SimulationError>
where
    D: Fn(f64, f64, f64, f64, [f64; N]) -> [f64; N],
    C: Fn([f64; N]) -> S,
{
    const { assert!(COUNTS == 1 || COUNTS == 2, "one or two counts") };
    // Written this way, as before the vaccination count existed, the check
    // keeps the fixed-step loop as fast as it was: `assert_eq!` of
    // `compartment_names.len()` against `N - COUNTS` made a SIR run about a
    // tenth slower (measured, plan 033).
    assert_eq!(
        compartment_names.len() + COUNTS,
        N,
        "one name per compartment"
    );
    let compartments = N - COUNTS;
    let duration = settings.duration_days();
    let interval = adaptive.record_interval_days;
    let relative = adaptive.relative_tolerance;
    let absolute = adaptive.absolute_tolerance_fraction * population;
    let max_steps = settings.max_steps();

    // As for the fixed step: shaving a few ulps off keeps a whole number of
    // intervals (2.7 / 0.3 is 9.000000000000002) from gaining one more.
    let intervals = (duration / interval * (1.0 - 4.0 * f64::EPSILON))
        .ceil()
        .max(1.0);
    // The step limit also bounds the trajectory, so a tiny recording
    // interval cannot exhaust memory.
    if !intervals.is_finite() || intervals > max_steps as f64 {
        return Err(SimulationError::StepLimitExceeded);
    }
    let intervals = intervals as usize;
    // Times come from the index, not from repeated addition; the last one is
    // the duration itself.
    let record_time = |index: usize| {
        if index == intervals {
            duration
        } else {
            index as f64 * interval
        }
    };
    let mut trajectory = reserve_trajectory(
        intervals
            .checked_add(1)
            .ok_or(SimulationError::AllocationFailure)?,
    )?;
    let mut diagnostics = SimulationDiagnostics {
        steps_executed: 0,
        rejected_steps: 0,
        maximum_absolute_population_drift: 0.0,
        maximum_relative_population_drift: 0.0,
        tolerated_negative_value_count: 0,
        vaccination_depletions: 0,
        first_vaccination_depletion_day: None,
    };
    let observe = |time_days, state: [f64; N]| Observation {
        time_days,
        cumulative_infections: state[compartments],
        cumulative_vaccinations: if COUNTS == 2 { state[N - 1] } else { 0.0 },
        state: to_state(state),
    };
    // Size of an acceptable error in each entry between two states.
    let scale = |index: usize, before: &[f64; N], after: &[f64; N]| {
        absolute + relative * before[index].abs().max(after[index].abs())
    };
    // The error norm covers the compartments and the cumulative infections.
    // The cumulative vaccinations, if present, are left out: they are the
    // integral of a controlled quantity, and leaving them out keeps every
    // run's steps exactly as they were before the count existed.
    let controlled = compartments + 1;
    let root_mean_square = |entry: &dyn Fn(usize) -> f64| {
        ((0..controlled).map(|i| entry(i).powi(2)).sum::<f64>() / controlled as f64).sqrt()
    };

    let mut state = initial;
    let mut time = 0.0;
    check_state(
        &state[..compartments],
        compartment_names,
        population,
        &mut diagnostics,
    )?;
    trajectory.push(observe(time, state));
    let mut next_record = 1;

    let mut stops = settings.change_days_in_run();
    stops.push(duration);
    let mut step_size = 0.0;
    let mut rejected_last = false;
    // The dose schedule's segment whose campaign ran out of susceptibles; it
    // stays stopped until the next change of the schedule.
    let mut depleted_segment = None;
    for (segment, &stop) in stops.iter().enumerate() {
        let multiplier = settings.multiplier_at(time);
        let vaccination_rate = settings.vaccination_rate_at(time);
        let (dose_segment, scheduled_doses) = settings.doses_at(time);
        let doses = std::cell::Cell::new(if depleted_segment == Some(dose_segment) {
            0.0
        } else {
            scheduled_doses
        });
        let slope_at = |time: f64, values: [f64; N]| {
            derivative(time, multiplier, vaccination_rate, doses.get(), values)
        };
        // Evaluated afresh at every stop: the end slope of the step before
        // belongs to the parameters of the segment before.
        let mut slope = slope_at(time, state);
        if segment == 0 {
            // Hairer's rule for a first step (`HINIT` in DOPRI5): a small
            // explicit Euler step estimates the second derivative.
            let initial_scale = |index: usize| scale(index, &state, &state);
            let size = root_mean_square(&|i| state[i] / initial_scale(i));
            let speed = root_mean_square(&|i| slope[i] / initial_scale(i));
            let guess = if size < 1e-5 || speed < 1e-5 {
                1e-6
            } else {
                0.01 * size / speed
            }
            .min(max_step_days)
            .min(stop);
            let probe: [f64; N] = std::array::from_fn(|i| state[i] + guess * slope[i]);
            let probe_slope = slope_at(guess, probe);
            let curvature =
                root_mean_square(&|i| (probe_slope[i] - slope[i]) / initial_scale(i)) / guess;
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
            // Land exactly on the stop. When a little more than one step is
            // left, two halves avoid a sliver of a last step without ever
            // exceeding the cap.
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
            let mut trial = dp54_step(time, state, slope, step, slope_at)?;
            let error = root_mean_square(&|i| trial.error[i] / scale(i, &state, &trial.state));
            let factor = if error == 0.0 {
                LARGEST_FACTOR
            } else {
                // The error of the embedded pair falls with the fifth power
                // of the step.
                (SAFETY * error.powf(-0.2)).clamp(SMALLEST_FACTOR, LARGEST_FACTOR)
            };
            // An estimate that is not a number is rejected too.
            if error.is_nan() || error > 1.0 {
                diagnostics.rejected_steps += 1;
                step_size = step * factor.min(1.0);
                rejected_last = true;
                continue;
            }

            // A dose campaign that would take the susceptibles below 0 within
            // this step: take the step only as far as they last (a shorter
            // step than one error control accepted), and stop the campaign
            // there, as at a schedule change.
            let mut step = step;
            let depletes = doses.get() > 0.0 && trial.state[0] < 0.0;
            if depletes {
                step = depletion_step(step, |length| {
                    dp54_step(time, state, slope, length, slope_at)
                        .ok()
                        .map(|shorter| shorter.state[0])
                });
                diagnostics.vaccination_depletions += 1;
                diagnostics
                    .first_vaccination_depletion_day
                    .get_or_insert(time + step);
                depleted_segment = Some(dose_segment);
                doses.set(0.0);
                if step == 0.0 {
                    // Already out of susceptibles at the start of the step.
                    slope = slope_at(time, state);
                    continue;
                }
                doses.set(scheduled_doses);
                trial = dp54_step(time, state, slope, step, slope_at)?;
                doses.set(0.0);
            }
            diagnostics.steps_executed += 1;
            let landed = step == remaining;
            let end = if landed { stop } else { time + step };
            check_state(
                &trial.state[..compartments],
                compartment_names,
                population,
                &mut diagnostics,
            )?;
            while next_record <= intervals && record_time(next_record) <= end {
                let at = record_time(next_record);
                let values = if at == end {
                    trial.state
                } else {
                    // Between steps the observation comes from the dense
                    // output, and is held to the same checks.
                    let values = trial.interpolate((at - time) / step);
                    check_state(
                        &values[..compartments],
                        compartment_names,
                        population,
                        &mut diagnostics,
                    )?;
                    values
                };
                trajectory.push(observe(at, values));
                next_record += 1;
            }

            // A step cut short by a dose campaign running out says nothing
            // about the step size: the next step keeps the one in use.
            if !depletes {
                let proposed = if rejected_last {
                    // No growth right after a rejection.
                    step * factor.min(1.0)
                } else {
                    step * factor
                };
                // A step shortened to reach a stop says nothing against the
                // step in use.
                step_size = if step < step_size && !rejected_last {
                    proposed.max(step_size)
                } else {
                    proposed
                };
            }
            rejected_last = false;
            state = trial.state;
            // After a depletion the end slope belongs to the campaign.
            slope = if depletes {
                slope_at(end, trial.state)
            } else {
                trial.end_slope
            };
            time = end;
        }
    }
    Ok(SimulationOutput {
        trajectory,
        diagnostics,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::cell::Cell;

    use crate::schedule::TransmissionSchedule;

    type Output = Result<SimulationOutput<[f64; 2]>, SimulationError>;

    fn settings(duration_days: f64, record_interval_days: f64) -> SimulationSettings {
        SimulationSettings::adaptive(duration_days, record_interval_days).unwrap()
    }

    fn controls(settings: &SimulationSettings) -> AdaptiveStep {
        match settings.stepping() {
            crate::settings::Stepping::Adaptive(adaptive) => adaptive,
            crate::settings::Stepping::Fixed(_) => {
                unreachable!("these tests use adaptive settings")
            }
        }
    }

    /// Runs a two-compartment system whose population is the initial sum,
    /// with an accumulator that stays at zero and a step cap of one day.
    fn run<D>(initial: [f64; 2], settings: &SimulationSettings, derivative: D) -> Output
    where
        D: Fn(f64, f64, [f64; 2]) -> [f64; 2],
    {
        run_adaptive::<3, 1, _, _, _>(
            [initial[0], initial[1], 0.0],
            initial.iter().sum(),
            settings,
            controls(settings),
            1.0,
            |time, multiplier, _, _, [a, b, _]| {
                let [da, db] = derivative(time, multiplier, [a, b]);
                [da, db, 0.0]
            },
            |[a, b, _]| [a, b],
            &["a", "b"],
        )
    }

    /// A tenth of `a` moves to `b` per day.
    fn decay(_: f64, _: f64, [a, _]: [f64; 2]) -> [f64; 2] {
        [-0.1 * a, 0.1 * a]
    }

    fn times(output: &SimulationOutput<[f64; 2]>) -> Vec<f64> {
        output.trajectory.iter().map(|o| o.time_days).collect()
    }

    #[test]
    fn adaptive_driver_records_on_the_interval_and_at_the_end() {
        let output = run([100.0, 0.0], &settings(3.5, 1.0), decay).unwrap();
        assert_eq!(times(&output), [0.0, 1.0, 2.0, 3.0, 3.5]);
        let output = run([100.0, 0.0], &settings(2.7, 0.3), decay).unwrap();
        assert_eq!(output.trajectory.len(), 10);
        assert_eq!(output.trajectory[9].time_days, 2.7);
        let output = run([100.0, 0.0], &settings(0.5, 1.0), decay).unwrap();
        assert_eq!(times(&output), [0.0, 0.5]);
    }

    #[test]
    fn adaptive_driver_follows_the_exact_decay() {
        let output = run([100.0, 0.0], &settings(20.0, 1.0), decay).unwrap();
        for observation in &output.trajectory {
            let exact = 100.0 * (-0.1 * observation.time_days).exp();
            assert!((observation.state[0] - exact).abs() < 1e-5);
        }
        // The cap of one day needs at least twenty steps.
        assert!(output.diagnostics.steps_executed >= 20);
    }

    #[test]
    fn adaptive_driver_stops_exactly_at_a_schedule_change() {
        let schedule = TransmissionSchedule::new(&[(3.3, 0.5)]).unwrap();
        let settings = settings(10.0, 1.0)
            .with_transmission_schedule(schedule)
            .unwrap();
        // The latest time evaluated with the first multiplier, and the
        // earliest with the second: no stage may reach across day 3.3.
        let (last_before, first_after) = (Cell::new(0.0_f64), Cell::new(f64::INFINITY));
        run([100.0, 0.0], &settings, |time, multiplier, [a, _]| {
            if multiplier == 1.0 {
                last_before.set(last_before.get().max(time));
            } else {
                first_after.set(first_after.get().min(time));
            }
            [-0.1 * multiplier * a, 0.1 * multiplier * a]
        })
        .unwrap();
        // The last stage of the step that lands on day 3.3 is evaluated at
        // `time + step`, which can differ from 3.3 in the last place.
        assert!(
            (last_before.get() - 3.3).abs() < 1e-12,
            "{}",
            last_before.get()
        );
        assert_eq!(first_after.get(), 3.3);
    }

    #[test]
    fn adaptive_driver_rejects_a_negative_accepted_state() {
        // A constant outflow empties `a` and carries on below zero.
        let drain = |_: f64, _: f64, _: [f64; 2]| [-10.0, 10.0];
        assert_eq!(
            run([5.0, 95.0], &settings(10.0, 5.0), drain).unwrap_err(),
            SimulationError::NegativeCompartment { compartment: "a" }
        );
    }

    #[test]
    fn adaptive_driver_rejects_a_negative_interpolated_observation() {
        // `a` dips below zero only between two accepted steps: it follows
        // (t - 0.5)^2 - 0.01, which is 0.15 at the end of the single step,
        // day 0.9, and -0.0075 at the record on day 0.45: only the dense
        // output is negative.
        let dip = |time: f64, _: f64, _: [f64; 2]| {
            let rate = 2.0 * (time - 0.5);
            [rate, -rate]
        };
        let settings = settings(0.9, 0.45).with_tolerances(1.0, 1.0).unwrap();
        // Started higher, `a` stays positive and the whole run is one step.
        let positive = run([1.0, 99.0], &settings, dip).unwrap();
        assert_eq!(positive.diagnostics.steps_executed, 1);
        assert_eq!(times(&positive), [0.0, 0.45, 0.9]);
        assert_eq!(
            run([0.24, 99.76], &settings, dip).unwrap_err(),
            SimulationError::NegativeCompartment { compartment: "a" }
        );
    }

    #[test]
    fn adaptive_driver_rejects_population_drift() {
        let leak = |_: f64, _: f64, [a, _]: [f64; 2]| [-0.1 * a, 0.0];
        assert_eq!(
            run([100.0, 0.0], &settings(10.0, 1.0), leak).unwrap_err(),
            SimulationError::PopulationConservationViolation
        );
    }

    #[test]
    fn adaptive_driver_counts_rejected_steps_towards_the_limit() {
        let limited = settings(20.0, 1.0).with_max_steps(5).unwrap();
        assert_eq!(
            run([100.0, 0.0], &limited, decay).unwrap_err(),
            SimulationError::StepLimitExceeded
        );
        let output = run([100.0, 0.0], &settings(20.0, 1.0), decay).unwrap();
        let diagnostics = output.diagnostics;
        assert!(diagnostics.steps_executed + diagnostics.rejected_steps <= 1_000_000);
    }
}
