use crate::result::Observation;

/// The error of classical RK4 falls by about `2^4 = 16` when the step is
/// halved, so the difference between a run and the same run at half the step
/// is about 15/16 of the first run's error.
pub(crate) const RICHARDSON_FACTOR: f64 = 16.0 / 15.0;

/// Estimated error that the numerical integration introduces into a
/// simulation.
///
/// The estimate compares the run with a finer one: for a fixed step, the
/// same run with every step split into two equal halves; for adaptive
/// settings, the same run with both tolerances divided by 32. It is an
/// estimate of the discretisation error, not a bound: how far the numerical
/// trajectory is from the exact solution of the model equations. It says
/// nothing about how well the model describes a real outbreak.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StepErrorEstimate {
    /// Estimated largest absolute error, in individuals, of any compartment,
    /// of the cumulative infections or of the cumulative vaccinations at any
    /// recorded time.
    pub max_absolute_error: f64,
    /// `max_absolute_error` divided by the initial population.
    pub max_relative_error: f64,
}

/// Compares a run with its refined run, which must hold observations at
/// the same times (see `SimulationSettings::refined`): every compartment,
/// the cumulative infections and the cumulative vaccinations. The largest
/// difference is multiplied by `correction`, which accounts for the error
/// left in the refined run.
pub(crate) fn estimate_step_error<S, const N: usize>(
    run: &[Observation<S>],
    refined_run: &[Observation<S>],
    population: f64,
    compartments: impl Fn(&S) -> [f64; N],
    correction: f64,
) -> StepErrorEstimate {
    debug_assert_eq!(run.len(), refined_run.len());
    let mut max_difference = 0.0_f64;
    for (coarse, fine) in run.iter().zip(refined_run) {
        debug_assert_eq!(coarse.time_days, fine.time_days);
        max_difference =
            max_difference.max((coarse.cumulative_infections - fine.cumulative_infections).abs());
        // 0 in both runs without vaccination, so such estimates are unchanged.
        max_difference = max_difference
            .max((coarse.cumulative_vaccinations - fine.cumulative_vaccinations).abs());
        let (coarse, fine) = (compartments(&coarse.state), compartments(&fine.state));
        for index in 0..N {
            max_difference = max_difference.max((coarse[index] - fine[index]).abs());
        }
    }
    let max_absolute_error = correction * max_difference;
    StepErrorEstimate {
        max_absolute_error,
        max_relative_error: max_absolute_error / population,
    }
}
