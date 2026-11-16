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

/// Rate parameters of the SEIR model, constant for the whole simulation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SeirParameters {
    /// Transmission rate in inverse days; must be finite and non-negative.
    pub beta_per_day: f64,
    /// Rate of progression from exposed to infectious in inverse days; must
    /// be finite and strictly positive.
    pub sigma_per_day: f64,
    /// Recovery rate in inverse days; must be finite and strictly positive.
    pub gamma_per_day: f64,
    /// Per-capita birth rate and death rate, per day; 0 for a closed
    /// population. Births enter the susceptible compartment at
    /// `mu_per_day * N`, and every compartment loses `mu_per_day` times its
    /// size per day, so the population stays constant.
    pub mu_per_day: f64,
}

/// Population counts in each SEIR compartment, used by both
/// [`simulate_seir`] and [`simulate_seirs`](crate::simulate_seirs).
///
/// Counts are expected values and may be fractional. Every compartment must
/// be finite and non-negative, and the total must be finite and strictly
/// positive.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SeirState {
    /// Individuals who can become infected.
    pub susceptible: f64,
    /// Infected individuals who are not yet infectious.
    pub exposed: f64,
    /// Individuals who are currently infectious.
    pub infected: f64,
    /// Individuals who have recovered and are immune: for good in SEIR, until
    /// their immunity wanes in SEIRS.
    pub recovered: f64,
}

impl SeirParameters {
    pub(crate) fn validate(&self) -> Result<(), SimulationError> {
        validation::non_negative_rate("beta_per_day", self.beta_per_day)?;
        validation::positive_rate("sigma_per_day", self.sigma_per_day)?;
        validation::positive_rate("gamma_per_day", self.gamma_per_day)?;
        validation::non_negative_rate("mu_per_day", self.mu_per_day)
    }

    /// Model-derived effective reproduction number in `state`: `R0 * S / N`,
    /// where `N` is the total of `state`.
    ///
    /// It is the average number of people one infected person infects while a
    /// fraction `S / N` of the population is still susceptible. Because
    /// `d(E + I)/dt = gamma * I * (effective R - 1)`, the exposed and infected
    /// together grow while it is above 1 and decline while it is below 1. For
    /// a state returned by [`simulate_seir`], `N` equals the initial population
    /// to within the population drift tolerance of `1e-9`.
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
    pub fn effective_reproduction_number(&self, state: &SeirState) -> Result<f64, SimulationError> {
        self.validate()?;
        let r0 = basic_reproduction_number(self.beta_per_day, self.removal_rate())?;
        effective_reproduction_number(
            r0,
            state.susceptible,
            state.susceptible + state.exposed + state.infected + state.recovered,
        )
    }
}

impl SeirState {
    /// Validates the state and returns the total population it defines.
    pub(crate) fn initial_population(&self) -> Result<f64, SimulationError> {
        validation::initial_population(&[
            ("susceptible", self.susceptible),
            ("exposed", self.exposed),
            ("infected", self.infected),
            ("recovered", self.recovered),
        ])
    }
}

/// Simulates the deterministic SEIR model: with a fixed-step classical RK4
/// integrator, or, for [`SimulationSettings::adaptive`] settings, with a
/// solver that chooses its own steps.
///
/// The model assumes a homogeneously mixing population of constant size with constant
/// parameters and permanent immunity. Only the infected compartment
/// transmits; the exposed compartment is a latent, non-infectious stage.
/// Transmission is frequency-dependent, with `N` fixed at the initial total
/// population:
///
/// ```text
/// dS/dt = -beta * S * I / N
/// dE/dt =  beta * S * I / N - sigma * E
/// dI/dt =  sigma * E - gamma * I
/// dR/dt =  gamma * I
/// ```
///
/// With `mu_per_day > 0`, births enter `S` at `mu * N` and every compartment
/// loses `mu` times its size per day, so `N` stays constant. Then
/// `R0 = beta * sigma / ((sigma + mu) * (gamma + mu))`, the infection does not burn out, so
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
/// use episim_core::{SeirParameters, SeirState, SimulationSettings, simulate_seir};
///
/// let parameters = SeirParameters {
///     beta_per_day: 0.5,
///     sigma_per_day: 0.2,
///     gamma_per_day: 0.1,
///     mu_per_day: 0.0,
/// };
/// let initial_state = SeirState {
///     susceptible: 980.0,
///     exposed: 10.0,
///     infected: 10.0,
///     recovered: 0.0,
/// };
/// let settings = SimulationSettings::new(160.0, 0.25)?;
///
/// let result = simulate_seir(parameters, initial_state, settings)?;
///
/// assert_eq!(result.trajectory.last().unwrap().time_days, 160.0);
/// assert!(result.metrics.peak_infectious > initial_state.infected);
/// # Ok::<(), episim_core::SimulationError>(())
/// ```
pub fn simulate_seir(
    parameters: SeirParameters,
    initial_state: SeirState,
    settings: SimulationSettings,
) -> Result<SimulationResult<SeirState>, SimulationError> {
    simulate::<5, 6, _>(&parameters, initial_state, settings)
}

/// Estimates the error that the timestep introduces into [`simulate_seir`] for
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
/// Returns any [`SimulationError`] that [`simulate_seir`] returns for either run.
///
/// # Examples
///
/// ```
/// use episim_core::{SeirParameters, SeirState, SimulationSettings, estimate_seir_step_error};
///
/// let parameters = SeirParameters {
///     beta_per_day: 0.5,
///     sigma_per_day: 0.2,
///     gamma_per_day: 0.1,
///     mu_per_day: 0.0,
/// };
/// let initial_state = SeirState {
///     susceptible: 980.0,
///     exposed: 10.0,
///     infected: 10.0,
///     recovered: 0.0,
/// };
///
/// let coarse = estimate_seir_step_error(parameters, initial_state, SimulationSettings::new(160.0, 1.0)?)?;
/// let fine = estimate_seir_step_error(parameters, initial_state, SimulationSettings::new(160.0, 0.25)?)?;
///
/// // A quarter of the step gives roughly 4^4 = 256 times less error.
/// assert!(fine.max_absolute_error < coarse.max_absolute_error / 100.0);
/// assert!(fine.max_relative_error < 1e-6);
/// # Ok::<(), episim_core::SimulationError>(())
/// ```
pub fn estimate_seir_step_error(
    parameters: SeirParameters,
    initial_state: SeirState,
    settings: SimulationSettings,
) -> Result<StepErrorEstimate, SimulationError> {
    estimate::<5, 6, _>(&parameters, initial_state, settings)
}

impl Model<5> for SeirParameters {
    type State = SeirState;
    const COMPARTMENTS: &'static [&'static str] =
        &["susceptible", "exposed", "infected", "recovered"];

    fn validate(&self) -> Result<(), SimulationError> {
        SeirParameters::validate(self)
    }

    fn population(state: &SeirState) -> Result<f64, SimulationError> {
        state.initial_population()
    }

    fn beta(&self) -> f64 {
        self.beta_per_day
    }

    fn removal_rate(&self) -> f64 {
        // (gamma + mu) * (sigma + mu) / sigma: an infection ends by recovery
        // or death, and only sigma / (sigma + mu) of the exposed live to
        // become infectious. In this form it is exactly gamma when mu is 0.
        (self.gamma_per_day + self.mu_per_day) * (1.0 + self.mu_per_day / self.sigma_per_day)
    }

    fn fastest_rate(&self, beta_per_day: f64) -> f64 {
        let (sigma_per_day, gamma_per_day) = (self.sigma_per_day, self.gamma_per_day);
        if self.mu_per_day > 0.0 {
            // With births and deaths the recovered return to the susceptible
            // pool, as under waning, so this is the SEIRS limit with
            // omega = 0 and mu counted in all three outflows. Measured; see
            // `tests/stability_evidence_tests.rs`.
            return beta_per_day + sigma_per_day + gamma_per_day + 3.0 * self.mu_per_day;
        }
        // Exposed and infected feed each other (E -> I by progression, I -> E by
        // transmission), so together they decay faster than sigma or gamma alone.
        // This is the fast eigenvalue of that pair in a fully susceptible
        // population, where the coupling is strongest.
        // Computed on rates divided by a power of two near the largest, which is
        // exact, so the squares and products cannot overflow or underflow.
        let scale = beta_per_day
            .max(sigma_per_day)
            .max(gamma_per_day)
            .log2()
            .floor()
            .exp2();
        let (beta, sigma, gamma) = (
            beta_per_day / scale,
            sigma_per_day / scale,
            gamma_per_day / scale,
        );
        let coupled_rate = scale
            * ((sigma + gamma) / 2.0 + (((sigma - gamma) / 2.0).powi(2) + sigma * beta).sqrt());
        // Susceptibles empty at up to beta per day.
        beta_per_day.max(coupled_rate)
    }

    fn to_array(state: &SeirState) -> [f64; 5] {
        [
            state.susceptible,
            state.exposed,
            state.infected,
            state.recovered,
            0.0,
        ]
    }

    fn from_array([susceptible, exposed, infected, recovered, _]: [f64; 5]) -> SeirState {
        SeirState {
            susceptible,
            exposed,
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
        [susceptible, exposed, infected, recovered, _]: [f64; 5],
    ) -> [f64; 5] {
        // Dividing first avoids multiplying two large population values.
        let infection_flow = beta_per_day * (susceptible / population) * infected;
        let progression_flow = self.sigma_per_day * exposed;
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
            infection_flow - progression_flow - mu * exposed,
            progression_flow - recovery_flow - mu * infected,
            recovery_flow + vaccination_flow - mu * recovered,
            infection_flow,
        ]
    }

    fn infectious(state: &SeirState) -> f64 {
        state.infected
    }

    fn model_metrics(
        &self,
        metrics: &mut EpidemicMetrics,
        initial: &SeirState,
        population: f64,
        final_multiplier: f64,
        final_vaccination_rate: f64,
    ) {
        let (sigma_per_day, gamma_per_day, mu_per_day) =
            (self.sigma_per_day, self.gamma_per_day, self.mu_per_day);
        let r0 = metrics.basic_reproduction_number;
        metrics.herd_immunity_threshold = Some(herd_immunity_threshold(r0));
        if mu_per_day == 0.0 {
            metrics.final_size_fraction = Some(final_size_fraction(
                initial.susceptible,
                initial.exposed + initial.infected,
                population,
                r0,
            ));
            return;
        }
        // With births the infection does not burn out, so there is no final
        // size but an endemic equilibrium: S* = N / R0 and
        // sigma * E* = (gamma + mu) * I*, and the recovered balance
        // mu * R* = gamma * I* + nu * S* with R* = N - S* - E* - I* gives
        // I* / N = (1 - 1/R0 - (nu/mu) / R0) / (1 + (gamma + mu)/sigma + gamma/mu).
        // When the numerator is not positive the infection dies out, and
        // with nobody exposed or infected at the start it can never take
        // hold. R0 is scaled by the multiplier, and nu is the vaccination
        // rate, the run ends under.
        let effective_r0 = r0 * final_multiplier;
        let herd = herd_immunity_threshold(effective_r0);
        metrics.endemic_prevalence =
            Some(if initial.exposed + initial.infected > 0.0 && herd > 0.0 {
                ((herd - final_vaccination_rate / mu_per_day / effective_r0)
                    / (1.0
                        + (gamma_per_day + mu_per_day) / sigma_per_day
                        + gamma_per_day / mu_per_day))
                    .max(0.0)
            } else {
                0.0
            });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const INVALID_RATES: [f64; 5] = [0.0, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY];

    const VALID_PARAMETERS: SeirParameters = SeirParameters {
        beta_per_day: 0.3,
        sigma_per_day: 0.2,
        gamma_per_day: 0.1,
        mu_per_day: 0.0,
    };

    const VALID_STATE: SeirState = SeirState {
        susceptible: 980.0,
        exposed: 10.0,
        infected: 10.0,
        recovered: 0.0,
    };

    #[test]
    fn seir_accepts_zero_beta_and_positive_sigma_gamma() {
        let parameters = SeirParameters {
            beta_per_day: 0.0,
            ..VALID_PARAMETERS
        };
        assert_eq!(parameters.validate(), Ok(()));
        assert_eq!(VALID_STATE.initial_population(), Ok(1000.0));
    }

    #[test]
    fn seir_rejects_invalid_sigma() {
        for sigma_per_day in INVALID_RATES {
            let parameters = SeirParameters {
                sigma_per_day,
                ..VALID_PARAMETERS
            };
            assert_eq!(
                parameters.validate(),
                Err(SimulationError::InvalidParameter {
                    name: "sigma_per_day"
                }),
                "sigma {sigma_per_day}"
            );
        }
    }

    #[test]
    fn seir_rejects_invalid_gamma() {
        for gamma_per_day in INVALID_RATES {
            let parameters = SeirParameters {
                gamma_per_day,
                ..VALID_PARAMETERS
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
    fn seir_rejects_negative_or_non_finite_compartments() {
        for invalid in [-1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let cases = [
                (
                    "susceptible",
                    SeirState {
                        susceptible: invalid,
                        ..VALID_STATE
                    },
                ),
                (
                    "exposed",
                    SeirState {
                        exposed: invalid,
                        ..VALID_STATE
                    },
                ),
                (
                    "infected",
                    SeirState {
                        infected: invalid,
                        ..VALID_STATE
                    },
                ),
                (
                    "recovered",
                    SeirState {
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
    fn seir_rejects_zero_or_overflowed_total_population() {
        let zero = SeirState {
            susceptible: 0.0,
            exposed: 0.0,
            infected: 0.0,
            recovered: 0.0,
        };
        assert_eq!(
            zero.initial_population(),
            Err(SimulationError::InvalidPopulation)
        );

        // Each compartment is finite; only the sum overflows.
        let overflowed = SeirState {
            susceptible: f64::MAX,
            exposed: 0.0,
            infected: 0.0,
            recovered: f64::MAX,
        };
        assert_eq!(
            overflowed.initial_population(),
            Err(SimulationError::InvalidPopulation)
        );
    }
}
