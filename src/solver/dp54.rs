//! One Dormand–Prince 5(4) step: a fifth-order solution, an embedded error
//! estimate, and a fourth-order dense output.
//!
//! Coefficients from Hairer, Nørsett and Wanner, *Solving Ordinary
//! Differential Equations I*, 2nd ed., Table II.5.2 (the method) and §II.6
//! (the dense output, as in their `DOPRI5` code).

use crate::error::SimulationError;

/// Stage times as fractions of the step; stages 6 and 7 are at its end.
const C: [f64; 5] = [1.0 / 5.0, 3.0 / 10.0, 4.0 / 5.0, 8.0 / 9.0, 1.0];

const A2: [f64; 1] = [1.0 / 5.0];
const A3: [f64; 2] = [3.0 / 40.0, 9.0 / 40.0];
const A4: [f64; 3] = [44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0];
const A5: [f64; 4] = [
    19372.0 / 6561.0,
    -25360.0 / 2187.0,
    64448.0 / 6561.0,
    -212.0 / 729.0,
];
const A6: [f64; 5] = [
    9017.0 / 3168.0,
    -355.0 / 33.0,
    46732.0 / 5247.0,
    49.0 / 176.0,
    -5103.0 / 18656.0,
];
/// Fifth-order weights on k1 to k6. They are also the weights of stage 7, so
/// its slope is the first slope of the next step ("first same as last").
const B: [f64; 6] = [
    35.0 / 384.0,
    0.0,
    500.0 / 1113.0,
    125.0 / 192.0,
    -2187.0 / 6784.0,
    11.0 / 84.0,
];
/// Fifth-order minus embedded fourth-order weights, on k1 to k7.
const E: [f64; 7] = [
    71.0 / 57600.0,
    0.0,
    -71.0 / 16695.0,
    71.0 / 1920.0,
    -17253.0 / 339200.0,
    22.0 / 525.0,
    -1.0 / 40.0,
];
/// Dense-output weights on k1 to k7.
const D: [f64; 7] = [
    -12715105075.0 / 11282082432.0,
    0.0,
    87487479700.0 / 32700410799.0,
    -10690763975.0 / 1880347072.0,
    701980252875.0 / 199316789632.0,
    -1453857185.0 / 822651844.0,
    69997945.0 / 29380423.0,
];

/// Result of one trial step.
#[derive(Debug)]
pub(crate) struct Dp54Step<const N: usize> {
    /// Fifth-order solution at the end of the step.
    pub(crate) state: [f64; N],
    /// Fifth-order minus fourth-order solution, per entry: the estimate of
    /// the step's error.
    pub(crate) error: [f64; N],
    /// Slope at the end of the step, at `time + step`.
    pub(crate) end_slope: [f64; N],
    /// Coefficients of the dense output.
    dense: [[f64; N]; 5],
}

impl<const N: usize> Dp54Step<N> {
    /// State at fraction `theta` of the step, `0 <= theta <= 1`, to fourth
    /// order.
    pub(crate) fn interpolate(&self, theta: f64) -> [f64; N] {
        let rest = 1.0 - theta;
        let [r1, r2, r3, r4, r5] = &self.dense;
        std::array::from_fn(|i| {
            r1[i] + theta * (r2[i] + rest * (r3[i] + theta * (r4[i] + rest * r5[i])))
        })
    }
}

/// Advances `state` at `time` by one Dormand–Prince step of size `step`.
///
/// `start_slope` is the derivative at `(time, state)`: the `end_slope` of the
/// previous step when nothing changed in between. The derivative receives
/// each stage's own time. Every stage input, stage slope and the result is
/// checked for finiteness, as in `rk4_step`; judging the result's error and
/// sign is the caller's responsibility.
pub(crate) fn dp54_step<const N: usize, F>(
    time: f64,
    state: [f64; N],
    start_slope: [f64; N],
    step: f64,
    derivative: F,
) -> Result<Dp54Step<N>, SimulationError>
where
    F: Fn(f64, [f64; N]) -> [f64; N],
{
    if !step.is_finite() {
        return Err(SimulationError::InvalidTimeStep);
    }
    // `state + step * (weights . slopes)`.
    let combine = |weights: &[f64], slopes: &[[f64; N]]| -> [f64; N] {
        std::array::from_fn(|i| {
            let sum: f64 = weights.iter().zip(slopes).map(|(w, k)| w * k[i]).sum();
            state[i] + step * sum
        })
    };
    let slope_at = |stage, fraction: f64, input| {
        finite(
            stage,
            derivative(time + fraction * step, finite(stage, input)?),
        )
    };

    let k1 = finite("k1", start_slope)?;
    let k2 = slope_at("k2", C[0], combine(&A2, &[k1]))?;
    let k3 = slope_at("k3", C[1], combine(&A3, &[k1, k2]))?;
    let k4 = slope_at("k4", C[2], combine(&A4, &[k1, k2, k3]))?;
    let k5 = slope_at("k5", C[3], combine(&A5, &[k1, k2, k3, k4]))?;
    let k6 = slope_at("k6", C[4], combine(&A6, &[k1, k2, k3, k4, k5]))?;
    let next = finite("final", combine(&B, &[k1, k2, k3, k4, k5, k6]))?;
    let k7 = slope_at("k7", 1.0, next)?;

    let slopes = [k1, k2, k3, k4, k5, k6, k7];
    let weighted = |weights: &[f64; 7], i: usize| -> f64 {
        step * weights
            .iter()
            .zip(&slopes)
            .map(|(w, k)| w * k[i])
            .sum::<f64>()
    };
    let error = std::array::from_fn(|i| weighted(&E, i));
    let difference: [f64; N] = std::array::from_fn(|i| next[i] - state[i]);
    let bend: [f64; N] = std::array::from_fn(|i| step * k1[i] - difference[i]);
    let dense = [
        state,
        difference,
        bend,
        std::array::from_fn(|i| difference[i] - step * k7[i] - bend[i]),
        std::array::from_fn(|i| weighted(&D, i)),
    ];
    Ok(Dp54Step {
        state: next,
        error,
        end_slope: k7,
        dense,
    })
}

fn finite<const N: usize>(
    stage: &'static str,
    values: [f64; N],
) -> Result<[f64; N], SimulationError> {
    if values.iter().all(|value| value.is_finite()) {
        Ok(values)
    } else {
        Err(SimulationError::NonFiniteIntermediate { stage })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Integrates dy/dt = -y from y(0) = 1 to t = 1 with fixed steps,
    /// reusing each end slope, and returns the absolute error.
    fn decay_error(steps: usize) -> f64 {
        let step = 1.0 / steps as f64;
        let (mut state, mut slope) = ([1.0], [-1.0]);
        for index in 0..steps {
            let taken = dp54_step(index as f64 * step, state, slope, step, |_, [y]| [-y]).unwrap();
            (state, slope) = (taken.state, taken.end_slope);
        }
        (state[0] - (-1.0_f64).exp()).abs()
    }

    #[test]
    fn dp54_is_fifth_order() {
        let (coarse, fine) = (decay_error(10), decay_error(20));
        assert!(coarse < 1e-8, "{coarse}");
        // Halving the step divides a fifth-order error by about 2^5.
        let ratio = coarse / fine;
        assert!((25.0..40.0).contains(&ratio), "{ratio}");
    }

    #[test]
    fn dp54_error_estimate_is_one_order_below_the_solution() {
        // Over one step the fifth-order solution is off by O(h^6) and the
        // estimate, which is the embedded fourth-order solution's error, is
        // O(h^5): halving the step divides them by about 64 and 32.
        let one_step = |step: f64| {
            let taken = dp54_step(0.0, [1.0], [-1.0], step, |_, [y]| [-y]).unwrap();
            ((taken.state[0] - (-step).exp()).abs(), taken.error[0].abs())
        };
        let (coarse, fine) = (one_step(0.2), one_step(0.1));
        let (solution_ratio, estimate_ratio) = (coarse.0 / fine.0, coarse.1 / fine.1);
        assert!((50.0..80.0).contains(&solution_ratio), "{solution_ratio}");
        assert!((25.0..40.0).contains(&estimate_ratio), "{estimate_ratio}");
        // The estimate is the fourth-order solution's error, far above the
        // fifth-order one.
        assert!(fine.1 > 10.0 * fine.0);
        let fourth_order_error = |step: f64| {
            let taken = dp54_step(0.0, [1.0], [-1.0], step, |_, [y]| [-y]).unwrap();
            (taken.state[0] - taken.error[0] - (-step).exp()).abs()
        };
        assert!((fourth_order_error(0.1) - fine.1).abs() < 0.1 * fine.1);
    }

    #[test]
    fn dp54_dense_output_meets_both_ends() {
        let taken = dp54_step(0.0, [1.0], [-1.0], 0.1, |_, [y]| [-y]).unwrap();
        assert!((taken.interpolate(0.0)[0] - 1.0).abs() <= 1e-15);
        assert!((taken.interpolate(1.0)[0] - taken.state[0]).abs() <= 1e-15 * taken.state[0]);
    }

    #[test]
    fn dp54_dense_output_is_fourth_order_inside_the_step() {
        // Largest error of the dense output over the inside of one step.
        let inside_error = |step: f64| {
            let taken = dp54_step(0.0, [1.0], [-1.0], step, |_, [y]| [-y]).unwrap();
            [0.25, 0.5, 0.75]
                .into_iter()
                .map(|theta| (taken.interpolate(theta)[0] - (-theta * step).exp()).abs())
                .fold(0.0, f64::max)
        };
        let (coarse, fine) = (inside_error(0.2), inside_error(0.1));
        println!("dense output error: {coarse:e} at h = 0.2, {fine:e} at h = 0.1");
        assert!(fine < 1e-8, "{fine}");
        // A fourth-order interpolant is off by O(h^5) over one step.
        let ratio = coarse / fine;
        assert!((25.0..40.0).contains(&ratio), "{ratio}");
    }

    #[test]
    fn dp54_passes_the_stage_time() {
        // dy/dt = 2t from t = 1 to 1.5: the integral is 1.5^2 - 1 = 1.25.
        let taken = dp54_step(1.0, [0.0], [2.0], 0.5, |time, _| [2.0 * time]).unwrap();
        assert!((taken.state[0] - 1.25).abs() < 1e-14, "{}", taken.state[0]);
        assert_eq!(taken.end_slope, [3.0]);
    }

    #[test]
    fn dp54_reports_non_finite_stages() {
        assert_eq!(
            dp54_step(0.0, [1.0], [-1.0], 0.1, |_, _| [f64::NAN]).unwrap_err(),
            SimulationError::NonFiniteIntermediate { stage: "k2" }
        );
        assert_eq!(
            dp54_step(0.0, [1.0], [f64::INFINITY], 0.1, |_, [y]| [-y]).unwrap_err(),
            SimulationError::NonFiniteIntermediate { stage: "k1" }
        );
        assert_eq!(
            dp54_step(0.0, [1.0], [-1.0], f64::NAN, |_, [y]| [-y]).unwrap_err(),
            SimulationError::InvalidTimeStep
        );
    }

    #[test]
    fn dp54_error_estimate_conserves_a_conserved_sum() {
        // Everything leaving the first entry enters the second.
        let flow = |_, [a, _]: [f64; 2]| [-a, a];
        let taken = dp54_step(0.0, [1.0, 0.0], [-1.0, 1.0], 0.3, flow).unwrap();
        assert!((taken.error[0] + taken.error[1]).abs() <= 1e-18);
        let inside = taken.interpolate(0.3);
        assert!((inside[0] + inside[1] - 1.0).abs() <= 1e-15);
        assert!((taken.state[0] + taken.state[1] - 1.0).abs() <= 1e-15);
    }
}
