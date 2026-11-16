use crate::accuracy::StepErrorEstimate;
use crate::error::SimulationError;
use crate::metrics::{
    EpidemicMetrics, basic_reproduction_number, effective_reproduction_number, final_size_fraction,
    herd_immunity_threshold,
};
use crate::models::{Model, estimate, simulate};
use crate::result::SimulationResult;
use crate::settings::SimulationSettings;
use crate::validation;

/// Rate parameters of the SIR model, constant for the whole simulation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SirParameters {
    /// Transmission rate in inverse days; must be finite and non-negative.
    pub beta_per_day: f64,
    /// Recovery rate in inverse days; must be finite and strictly positive.
    pub gamma_per_day: f64,
    /// Per-capita birth rate and death rate, per day; 0 for a closed
    /// population. Births enter the susceptible compartment at
    /// `mu_per_day * N`, and every compartment loses `mu_per_day` times its
    /// size per day, so the population stays constant.
    pub mu_per_day: f64,
}

/// Population counts in each SIR compartment, used by both [`simulate_sir`]
/// and [`simulate_sirs`](crate::simulate_sirs).
///
/// Counts are expected values and may be fractional. Every compartment must
/// be finite and non-negative, and the total must be finite and strictly
/// positive.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SirState {
    /// Individuals who can become infected.
    pub susceptible: f64,
    /// Individuals who are currently infectious.
    pub infected: f64,
    /// Individuals who have recovered and are immune: for good in SIR, until
    /// their immunity wanes in SIRS.
    pub recovered: f64,
}

impl SirParameters {
    pub(crate) fn validate(&self) -> Result<(), SimulationError> {
        validation::non_negative_rate("beta_per_day", self.beta_per_day)?;
        validation::positive_rate("gamma_per_day", self.gamma_per_day)?;
        validation::non_negative_rate("mu_per_day", self.mu_per_day)
    }

    /// Model-derived effective reproduction number in `state`: `R0 * S / N`,
    /// where `N` is the total of `state`.
    ///
    /// It is the average number of people one infected person infects while a
    /// fraction `S / N` of the population is still susceptible. Because
    /// `dI/dt = gamma * I * (effective R - 1)`, the infected grow while it is
    /// above 1 and decline while it is below 1. For a state returned by
    /// [`simulate_sir`], `N` equals the initial population to within the
    /// population drift tolerance of `1e-9`.
    ///
    /// This is a property of the model. It is not an estimate of the effective
    /// reproduction number `Rt` that public-health agencies infer from case
    /// data.
    ///
    /// # Errors
    ///
    /// Returns [`SimulationError::InvalidParameter`] for an invalid rate,
    /// [`SimulationError::InvalidPopulation`] if the total of `state` is not
    /// finite and positive, and [`SimulationError::MetricOverflow`] if the
    /// result is not finite.
    ///
    /// # Examples
    ///
    /// ```
    /// use episim_core::{SimulationSettings, SirParameters, SirState, simulate_sir};
    ///
    /// let parameters = SirParameters { beta_per_day: 0.3, gamma_per_day: 0.1, mu_per_day: 0.0 };
    /// let initial_state = SirState { susceptible: 990.0, infected: 10.0, recovered: 0.0 };
    /// let result = simulate_sir(parameters, initial_state, SimulationSettings::new(160.0, 0.25)?)?;
    ///
    /// // R0 is 3 and 99% of the population starts susceptible.
    /// let start = parameters.effective_reproduction_number(&result.trajectory[0].state)?;
    /// assert!((start - 2.97).abs() < 1e-9);
    /// // By day 160 too few susceptibles remain to sustain transmission.
    /// let end = parameters.effective_reproduction_number(&result.trajectory.last().unwrap().state)?;
    /// assert!(end < 1.0);
    /// # Ok::<(), episim_core::SimulationError>(())
    /// ```
    pub fn effective_reproduction_number(&self, state: &SirState) -> Result<f64, SimulationError> {
        self.validate()?;
        let r0 = basic_reproduction_number(self.beta_per_day, self.removal_rate())?;
        effective_reproduction_number(
            r0,
            state.susceptible,
            state.susceptible + state.infected + state.recovered,
        )
    }
}

impl SirState {
    /// Validates the state and returns the total population it defines.
    pub(crate) fn initial_population(&self) -> Result<f64, SimulationError> {
        validation::initial_population(&[
            ("susceptible", self.susceptible),
            ("infected", self.infected),
            ("recovered", self.recovered),
        ])
    }
}

/// Simulates the deterministic SIR model: with a fixed-step classical RK4
/// integrator, or, for [`SimulationSettings::adaptive`] settings, with a
/// solver that chooses its own steps.
///
/// The model assumes a homogeneously mixing population of constant size with constant
/// parameters and permanent immunity. Transmission is frequency-dependent,
/// with `N` fixed at the initial total population:
///
/// ```text
/// dS/dt = -beta * S * I / N
/// dI/dt =  beta * S * I / N - gamma * I
/// dR/dt =  gamma * I
/// ```
///
/// With `mu_per_day > 0`, births enter `S` at `mu * N` and every compartment
/// loses `mu` times its size per day, so `N` stays constant. Then
/// `R0 = beta / (gamma + mu)`, the infection does not burn out, so
/// `final_size_fraction` is `None`, and the infected fraction of the
/// endemic equilibrium is reported as `endemic_prevalence`.
///
/// The returned trajectory starts at day zero, holds one observation per
/// integration step (per recording interval for adaptive settings), and ends
/// exactly at the requested duration.
///
/// # Errors
///
/// Returns a [`SimulationError`] if a parameter or the initial state is
/// invalid, if a fixed timestep is too large for stable integration with these
/// rates, if the settings require more steps than their limit or a
/// timestep too small to advance the clock, if the integration produces a
/// non-finite value, a materially negative compartment, or excessive
/// population drift, if a metric is not finite, or if the trajectory cannot
/// be allocated.
///
/// # Examples
///
/// ```
/// use episim_core::{SimulationSettings, SirParameters, SirState, simulate_sir};
///
/// let parameters = SirParameters { beta_per_day: 0.3, gamma_per_day: 0.1, mu_per_day: 0.0 };
/// let initial_state = SirState { susceptible: 990.0, infected: 10.0, recovered: 0.0 };
/// let settings = SimulationSettings::new(160.0, 0.25)?;
///
/// let result = simulate_sir(parameters, initial_state, settings)?;
///
/// assert_eq!(result.trajectory.last().unwrap().time_days, 160.0);
/// assert!(result.metrics.peak_infectious > initial_state.infected);
/// # Ok::<(), episim_core::SimulationError>(())
/// ```
pub fn simulate_sir(
    parameters: SirParameters,
    initial_state: SirState,
    settings: SimulationSettings,
) -> Result<SimulationResult<SirState>, SimulationError> {
    simulate::<4, 5, _>(&parameters, initial_state, settings)
}

/// Estimates the error that the timestep introduces into [`simulate_sir`] for
/// the same arguments.
///
/// The simulation is run twice, once as given and once with every step it
/// takes split into two equal halves, and the two trajectories are compared at every recorded time. This costs
/// about three times as much as one run. The refined run takes twice as many
/// steps; the step limit counts the steps of the original run.
///
/// The estimate assumes the timestep is small enough for the solver's error
/// to fall sixteenfold when the step is halved. In the reference scenarios
/// it was within 4% of the true error for every step the stability limit
/// accepts.
///
/// With [`SimulationSettings::adaptive`] settings the second run has both
/// tolerances divided by 32 instead, and the largest difference between the
/// two runs is reported as it is. Each of the two runs has its own step limit.
///
/// # Errors
///
/// Returns any [`SimulationError`] that [`simulate_sir`] returns for either run.
///
/// # Examples
///
/// ```
/// use episim_core::{SimulationSettings, SirParameters, SirState, estimate_sir_step_error};
///
/// let parameters = SirParameters { beta_per_day: 0.3, gamma_per_day: 0.1, mu_per_day: 0.0 };
/// let initial_state = SirState { susceptible: 990.0, infected: 10.0, recovered: 0.0 };
///
/// let coarse = estimate_sir_step_error(parameters, initial_state, SimulationSettings::new(160.0, 1.0)?)?;
/// let fine = estimate_sir_step_error(parameters, initial_state, SimulationSettings::new(160.0, 0.25)?)?;
///
/// // A quarter of the step gives roughly 4^4 = 256 times less error.
/// assert!(fine.max_absolute_error < coarse.max_absolute_error / 100.0);
/// assert!(fine.max_relative_error < 1e-6);
/// # Ok::<(), episim_core::SimulationError>(())
/// ```
pub fn estimate_sir_step_error(
    parameters: SirParameters,
    initial_state: SirState,
    settings: SimulationSettings,
) -> Result<StepErrorEstimate, SimulationError> {
    estimate::<4, 5, _>(&parameters, initial_state, settings)
}

impl Model<4> for SirParameters {
    type State = SirState;
    const COMPARTMENTS: &'static [&'static str] = &["susceptible", "infected", "recovered"];

    fn validate(&self) -> Result<(), SimulationError> {
        SirParameters::validate(self)
    }

    fn population(state: &SirState) -> Result<f64, SimulationError> {
        state.initial_population()
    }

    fn beta(&self) -> f64 {
        self.beta_per_day
    }

    fn removal_rate(&self) -> f64 {
        self.gamma_per_day + self.mu_per_day
    }

    fn fastest_rate(&self, beta_per_day: f64) -> f64 {
        if self.mu_per_day == 0.0 {
            // Susceptibles empty at up to beta per day and infected at gamma
            // per day; no state of the model decays faster than the larger of
            // the two.
            return beta_per_day.max(self.gamma_per_day);
        }
        // With births and deaths the recovered return to the susceptible
        // pool, as under waning, so this is the SIRS limit with omega = 0
        // and mu counted in both outflows. Measured; see
        // `tests/stability_evidence_tests.rs`.
        beta_per_day + self.gamma_per_day + 2.0 * self.mu_per_day
    }

    fn to_array(state: &SirState) -> [f64; 4] {
        [state.susceptible, state.infected, state.recovered, 0.0]
    }

    fn from_array([susceptible, infected, recovered, _]: [f64; 4]) -> SirState {
        SirState {
            susceptible,
            infected,
            recovered,
        }
    }

    fn derivative(
        &self,
        beta_per_day: f64,
        vaccination_rate: f64,
        doses_per_day: f64,
        population: f64,
        [susceptible, infected, recovered, _]: [f64; 4],
    ) -> [f64; 4] {
        // Dividing first avoids multiplying two large population values.
        let infection_flow = beta_per_day * (susceptible / population) * infected;
        let recovery_flow = self.gamma_per_day * infected;
        // Vaccination moves susceptibles straight to the recovered compartment;
        // it is not an infection, so the cumulative count ignores it.
        // A dose schedule adds a constant number of doses a day; 0.0 without
        // one, which leaves the flow as it was.
        let vaccination_flow = vaccination_rate * susceptible + doses_per_day;
        // Births enter the susceptible compartment at mu * N and every
        // compartment loses mu times its size, so the total stays N. A birth
        // is not an infection, so the cumulative count ignores it.
        let mu = self.mu_per_day;
        [
            -infection_flow - vaccination_flow + mu * (population - susceptible),
            infection_flow - recovery_flow - mu * infected,
            recovery_flow + vaccination_flow - mu * recovered,
            infection_flow,
        ]
    }

    fn infectious(state: &SirState) -> f64 {
        state.infected
    }

    fn model_metrics(
        &self,
        metrics: &mut EpidemicMetrics,
        initial: &SirState,
        population: f64,
        final_multiplier: f64,
        final_vaccination_rate: f64,
    ) {
        let (gamma_per_day, mu_per_day) = (self.gamma_per_day, self.mu_per_day);
        let r0 = metrics.basic_reproduction_number;
        metrics.herd_immunity_threshold = Some(herd_immunity_threshold(r0));
        if mu_per_day == 0.0 {
            metrics.final_size_fraction = Some(final_size_fraction(
                initial.susceptible,
                initial.infected,
                population,
                r0,
            ));
            return;
        }
        // With births the infection does not burn out, so there is no final
        // size but an endemic equilibrium: S* = N / R0, and the recovered
        // balance mu * R* = gamma * I* + nu * S* with R* = N - S* - I* gives
        // I* / N = (mu * (1 - 1/R0) - nu / R0) / (mu + gamma). When that is
        // not positive the infection dies out, and with nobody infected at
        // the start it can never take hold. R0 is scaled by the multiplier,
        // and nu is the vaccination rate, the run ends under.
        let effective_r0 = r0 * final_multiplier;
        let herd = herd_immunity_threshold(effective_r0);
        metrics.endemic_prevalence = Some(if initial.infected > 0.0 && herd > 0.0 {
            ((herd * mu_per_day - final_vaccination_rate / effective_r0)
                / (mu_per_day + gamma_per_day))
                .max(0.0)
        } else {
            0.0
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const INVALID_VALUES: [f64; 4] = [-1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY];

    const VALID_STATE: SirState = SirState {
        susceptible: 990.0,
        infected: 10.0,
        recovered: 0.0,
    };

    #[test]
    fn sir_accepts_zero_beta_and_positive_gamma() {
        let parameters = SirParameters {
            beta_per_day: 0.0,
            gamma_per_day: 0.1,
            mu_per_day: 0.0,
        };
        assert_eq!(parameters.validate(), Ok(()));
        assert_eq!(VALID_STATE.initial_population(), Ok(1000.0));
    }

    #[test]
    fn sir_rejects_negative_or_non_finite_beta() {
        for beta_per_day in INVALID_VALUES {
            let parameters = SirParameters {
                beta_per_day,
                gamma_per_day: 0.1,
                mu_per_day: 0.0,
            };
            assert_eq!(
                parameters.validate(),
                Err(SimulationError::InvalidParameter {
                    name: "beta_per_day"
                }),
                "beta {beta_per_day}"
            );
        }
    }

    #[test]
    fn sir_rejects_non_positive_or_non_finite_gamma() {
        for gamma_per_day in [0.0, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let parameters = SirParameters {
                beta_per_day: 0.3,
                gamma_per_day,
                mu_per_day: 0.0,
            };
            assert_eq!(
                parameters.validate(),
                Err(SimulationError::InvalidParameter {
                    name: "gamma_per_day"
                }),
                "gamma {gamma_per_day}"
            );
        }
    }

    #[test]
    fn sir_rejects_negative_or_non_finite_compartments() {
        for invalid in INVALID_VALUES {
            let cases = [
                (
                    "susceptible",
                    SirState {
                        susceptible: invalid,
                        ..VALID_STATE
                    },
                ),
                (
                    "infected",
                    SirState {
                        infected: invalid,
                        ..VALID_STATE
                    },
                ),
                (
                    "recovered",
                    SirState {
                        recovered: invalid,
                        ..VALID_STATE
                    },
                ),
            ];
            for (compartment, state) in cases {
                assert_eq!(
                    state.initial_population(),
                    Err(SimulationError::InvalidInitialState { compartment }),
                    "{compartment} = {invalid}"
                );
            }
        }
    }

    #[test]
    fn sir_rejects_zero_or_overflowed_total_population() {
        let zero = SirState {
            susceptible: 0.0,
            infected: 0.0,
            recovered: 0.0,
        };
        assert_eq!(
            zero.initial_population(),
            Err(SimulationError::InvalidPopulation)
        );

        // Each compartment is finite; only the sum overflows.
        let overflowed = SirState {
            susceptible: f64::MAX,
            infected: f64::MAX,
            recovered: 0.0,
        };
        assert_eq!(
            overflowed.initial_population(),
            Err(SimulationError::InvalidPopulation)
        );
    }

    #[test]
    fn sir_half_step_run_records_the_same_times() {
        let parameters = SirParameters {
            beta_per_day: 0.3,
            gamma_per_day: 0.1,
            mu_per_day: 0.0,
        };
        // Whole and fractional step counts, including quotients that round
        // across a whole number, with several recording intervals.
        let grids = [
            (10.0, 3.0),
            (7.3, 0.25),
            (1.0, 0.1),
            (609.6, 0.6),
            (2.7, 0.3),
            (40.0, 1.0),
        ];
        for (duration, step) in grids {
            for record_every in [1, 2, 3, 7, 1000] {
                let settings = SimulationSettings::new(duration, step)
                    .unwrap()
                    .with_record_every(record_every)
                    .unwrap();
                let run = simulate_sir(parameters, VALID_STATE, settings.clone()).unwrap();
                let half = simulate_sir(parameters, VALID_STATE, settings.refined()).unwrap();
                let times = |result: &SimulationResult<SirState>| -> Vec<f64> {
                    result.trajectory.iter().map(|o| o.time_days).collect()
                };
                assert_eq!(
                    times(&run),
                    times(&half),
                    "duration {duration}, step {step}, every {record_every}"
                );
                assert!(
                    half.diagnostics.steps_executed >= 2 * run.diagnostics.steps_executed - 1,
                    "duration {duration}, step {step}"
                );
            }
        }
    }
}
