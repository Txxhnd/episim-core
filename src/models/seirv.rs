use crate::accuracy::StepErrorEstimate;
use crate::error::SimulationError;
use crate::metrics::{EpidemicMetrics, basic_reproduction_number, effective_reproduction_number};
use crate::models::sirv::VaccineRates;
use crate::models::{Model, estimate, simulate};
use crate::result::SimulationResult;
use crate::settings::SimulationSettings;
use crate::validation;

/// Rate parameters of the SEIRV model: SEIR with a vaccinated compartment.
///
/// As [`SirvParameters`](crate::SirvParameters), with an exposed, not yet
/// infectious compartment that people leave at `sigma_per_day`. With an
/// efficacy of 1 and no vaccine waning it is
/// [`SeirParameters`](crate::SeirParameters) with vaccination.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SeirvParameters {
    /// Transmission rate in inverse days; must be finite and non-negative.
    pub beta_per_day: f64,
    /// Rate in inverse days at which exposed individuals become infectious;
    /// must be finite and strictly positive.
    pub sigma_per_day: f64,
    /// Recovery rate in inverse days; must be finite and strictly positive.
    pub gamma_per_day: f64,
    /// Per-capita birth rate and death rate, per day; 0 for a closed
    /// population.
    pub mu_per_day: f64,
    /// Reduction in susceptibility from vaccination, in `[0, 1]`.
    pub vaccine_efficacy: f64,
    /// Rate in inverse days at which vaccine protection wanes; finite and
    /// non-negative.
    pub vaccine_waning_per_day: f64,
    /// Fraction of births that enter `V`, vaccinated at birth, in `[0, 1]`;
    /// `0.0` for none. It has an effect only with `mu_per_day > 0`.
    pub birth_vaccination_coverage: f64,
}

/// Rate parameters of the SEIRSV model: SEIRS with a vaccinated
/// compartment. As [`SeirvParameters`], with immunity after infection that
/// wanes at `omega_per_day`. With an efficacy of 1 and
/// `vaccine_waning_per_day` equal to `omega_per_day` it is
/// [`SeirsParameters`](crate::SeirsParameters) with vaccination.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SeirsvParameters {
    /// Transmission rate in inverse days; must be finite and non-negative.
    pub beta_per_day: f64,
    /// Rate in inverse days at which exposed individuals become infectious;
    /// must be finite and strictly positive.
    pub sigma_per_day: f64,
    /// Recovery rate in inverse days; must be finite and strictly positive.
    pub gamma_per_day: f64,
    /// Rate in inverse days at which immunity after infection wanes; finite
    /// and non-negative.
    pub omega_per_day: f64,
    /// Per-capita birth rate and death rate, per day; 0 for a closed
    /// population.
    pub mu_per_day: f64,
    /// Reduction in susceptibility from vaccination, in `[0, 1]`.
    pub vaccine_efficacy: f64,
    /// Rate in inverse days at which vaccine protection wanes; finite and
    /// non-negative.
    pub vaccine_waning_per_day: f64,
    /// Fraction of births that enter `V`, vaccinated at birth, in `[0, 1]`;
    /// `0.0` for none. It has an effect only with `mu_per_day > 0`.
    pub birth_vaccination_coverage: f64,
}

/// Compartments of the SEIRV and SEIRSV models, in individuals.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SeirvState {
    /// Susceptible, unvaccinated individuals.
    pub susceptible: f64,
    /// Exposed individuals, infected but not yet infectious.
    pub exposed: f64,
    /// Infectious individuals.
    pub infected: f64,
    /// Individuals immune after infection.
    pub recovered: f64,
    /// Vaccinated individuals, protected to the vaccine's efficacy.
    pub vaccinated: f64,
}

impl SeirvState {
    pub(crate) fn initial_population(&self) -> Result<f64, SimulationError> {
        validation::initial_population(&[
            ("susceptible", self.susceptible),
            ("exposed", self.exposed),
            ("infected", self.infected),
            ("recovered", self.recovered),
            ("vaccinated", self.vaccinated),
        ])
    }
}

impl SeirvParameters {
    pub(crate) fn rates(&self) -> VaccineRates {
        VaccineRates {
            beta: self.beta_per_day,
            sigma: Some(self.sigma_per_day),
            gamma: self.gamma_per_day,
            omega: 0.0,
            mu: self.mu_per_day,
            efficacy: self.vaccine_efficacy,
            waning: self.vaccine_waning_per_day,
            birth_coverage: self.birth_vaccination_coverage,
        }
    }

    /// Model-derived effective reproduction number in `state`:
    /// `R0 * (S + (1 - efficacy) * V) / N`, where `N` is the total of `state`.
    ///
    /// # Errors
    ///
    /// As [`SeirParameters::effective_reproduction_number`](crate::SeirParameters::effective_reproduction_number).
    pub fn effective_reproduction_number(
        &self,
        state: &SeirvState,
    ) -> Result<f64, SimulationError> {
        seir_family_effective(self.rates(), false, state)
    }
}

impl SeirsvParameters {
    pub(crate) fn rates(&self) -> VaccineRates {
        VaccineRates {
            beta: self.beta_per_day,
            sigma: Some(self.sigma_per_day),
            gamma: self.gamma_per_day,
            omega: self.omega_per_day,
            mu: self.mu_per_day,
            efficacy: self.vaccine_efficacy,
            waning: self.vaccine_waning_per_day,
            birth_coverage: self.birth_vaccination_coverage,
        }
    }

    /// Model-derived effective reproduction number in `state`, as
    /// [`SeirvParameters::effective_reproduction_number`].
    ///
    /// # Errors
    ///
    /// As [`SeirParameters::effective_reproduction_number`](crate::SeirParameters::effective_reproduction_number).
    pub fn effective_reproduction_number(
        &self,
        state: &SeirvState,
    ) -> Result<f64, SimulationError> {
        seir_family_effective(self.rates(), true, state)
    }
}

fn seir_family_effective(
    rates: VaccineRates,
    waning_immunity: bool,
    state: &SeirvState,
) -> Result<f64, SimulationError> {
    rates.validate(waning_immunity)?;
    let r0 = basic_reproduction_number(rates.beta, rates.removal_rate())?;
    effective_reproduction_number(
        r0,
        state.susceptible + (1.0 - rates.efficacy) * state.vaccinated,
        state.susceptible + state.exposed + state.infected + state.recovered + state.vaccinated,
    )
}

/// Simulates the SEIRV model: SEIR with a vaccinated compartment and a
/// leaky vaccine. As [`simulate_sirv`](crate::simulate_sirv), with the
/// infections `beta (S + (1 - e) V) I / N` entering the exposed
/// compartment, which leaves at `sigma + mu`.
/// `R0 = beta sigma / ((sigma + mu) (gamma + mu))`.
///
/// # Errors
///
/// As [`simulate_seir`](crate::simulate_seir), and
/// [`SimulationError::InvalidParameter`] for an efficacy outside `[0, 1]`.
pub fn simulate_seirv(
    parameters: SeirvParameters,
    initial_state: SeirvState,
    settings: SimulationSettings,
) -> Result<SimulationResult<SeirvState>, SimulationError> {
    simulate::<6, 7, _>(&parameters, initial_state, settings)
}

/// Estimates the error that the timestep introduces into [`simulate_seirv`].
///
/// # Errors
///
/// Returns any [`SimulationError`] that [`simulate_seirv`] returns for either run.
pub fn estimate_seirv_step_error(
    parameters: SeirvParameters,
    initial_state: SeirvState,
    settings: SimulationSettings,
) -> Result<StepErrorEstimate, SimulationError> {
    estimate::<6, 7, _>(&parameters, initial_state, settings)
}

/// Simulates the SEIRSV model: [`simulate_seirv`]'s model with immunity
/// after infection that wanes at `omega`. With `R0 > 1` it settles at an
/// endemic equilibrium, reported as `endemic_prevalence`.
///
/// # Errors
///
/// As [`simulate_seirv`].
pub fn simulate_seirsv(
    parameters: SeirsvParameters,
    initial_state: SeirvState,
    settings: SimulationSettings,
) -> Result<SimulationResult<SeirvState>, SimulationError> {
    simulate::<6, 7, _>(&parameters, initial_state, settings)
}

/// Estimates the error that the timestep introduces into [`simulate_seirsv`].
///
/// # Errors
///
/// Returns any [`SimulationError`] that [`simulate_seirsv`] returns for either run.
pub fn estimate_seirsv_step_error(
    parameters: SeirsvParameters,
    initial_state: SeirvState,
    settings: SimulationSettings,
) -> Result<StepErrorEstimate, SimulationError> {
    estimate::<6, 7, _>(&parameters, initial_state, settings)
}

/// The derivative of `[S, E, I, R, V, C]`.
fn seir_family_derivative(
    rates: &VaccineRates,
    beta: f64,
    vaccination_rate: f64,
    doses_per_day: f64,
    population: f64,
    [susceptible, exposed, infected, recovered, vaccinated, _]: [f64; 6],
) -> [f64; 6] {
    // As SEIR, so that with an efficacy of 1 the arithmetic is SEIR's.
    let infection_flow = beta * (susceptible / population) * infected;
    let vaccinated_infection_flow =
        (1.0 - rates.efficacy) * beta * (vaccinated / population) * infected;
    let infections = infection_flow + vaccinated_infection_flow;
    let progression_flow = rates.sigma.unwrap_or(0.0) * exposed;
    let recovery_flow = rates.gamma * infected;
    let waning_flow = rates.omega * recovered;
    let vaccine_waning_flow = rates.waning * vaccinated;
    let vaccination_flow = vaccination_rate * susceptible + doses_per_day;
    let mu = rates.mu;
    // A fraction of births is vaccinated: they enter V instead of S. With no
    // coverage this is 0.0, and subtracting it changes nothing.
    let births_to_vaccinated = rates.birth_coverage * mu * population;
    [
        waning_flow + vaccine_waning_flow - infection_flow - vaccination_flow
            + mu * (population - susceptible)
            - births_to_vaccinated,
        infections - progression_flow - mu * exposed,
        progression_flow - recovery_flow - mu * infected,
        recovery_flow - waning_flow - mu * recovered,
        vaccination_flow - vaccinated_infection_flow - vaccine_waning_flow - mu * vaccinated
            + births_to_vaccinated,
        infections,
    ]
}

macro_rules! seir_family_model {
    ($parameters:ty, $waning_immunity:expr) => {
        impl Model<6> for $parameters {
            type State = SeirvState;
            const COMPARTMENTS: &'static [&'static str] = &[
                "susceptible",
                "exposed",
                "infected",
                "recovered",
                "vaccinated",
            ];

            fn validate(&self) -> Result<(), SimulationError> {
                self.rates().validate($waning_immunity)
            }

            fn population(state: &SeirvState) -> Result<f64, SimulationError> {
                state.initial_population()
            }

            fn beta(&self) -> f64 {
                self.beta_per_day
            }

            fn removal_rate(&self) -> f64 {
                self.rates().removal_rate()
            }

            fn fastest_rate(&self, beta_per_day: f64) -> f64 {
                self.rates().fastest_rate(beta_per_day)
            }

            fn to_array(state: &SeirvState) -> [f64; 6] {
                [
                    state.susceptible,
                    state.exposed,
                    state.infected,
                    state.recovered,
                    state.vaccinated,
                    0.0,
                ]
            }

            fn from_array(
                [susceptible, exposed, infected, recovered, vaccinated, _]: [f64; 6],
            ) -> SeirvState {
                SeirvState {
                    susceptible,
                    exposed,
                    infected,
                    recovered,
                    vaccinated,
                }
            }

            fn derivative(
                &self,
                beta_per_day: f64,
                vaccination_rate: f64,
                doses_per_day: f64,
                population: f64,
                values: [f64; 6],
            ) -> [f64; 6] {
                seir_family_derivative(
                    &self.rates(),
                    beta_per_day,
                    vaccination_rate,
                    doses_per_day,
                    population,
                    values,
                )
            }

            fn infectious(state: &SeirvState) -> f64 {
                state.infected
            }

            fn vaccinates(&self) -> bool {
                self.birth_vaccination_coverage > 0.0 && self.mu_per_day > 0.0
            }

            fn vaccination_count_flow(
                &self,
                vaccination_rate: f64,
                doses_per_day: f64,
                population: f64,
                values: &[f64],
            ) -> f64 {
                // Doses at birth count as vaccinations given.
                vaccination_rate * values[0]
                    + doses_per_day
                    + self.birth_vaccination_coverage * self.mu_per_day * population
            }

            fn model_metrics(
                &self,
                metrics: &mut EpidemicMetrics,
                initial: &SeirvState,
                population: f64,
                final_multiplier: f64,
                final_vaccination_rate: f64,
            ) {
                self.rates().model_metrics(
                    metrics,
                    initial.susceptible,
                    initial.exposed + initial.infected,
                    initial.vaccinated,
                    population,
                    final_multiplier,
                    final_vaccination_rate,
                );
            }
        }
    };
}

seir_family_model!(SeirvParameters, false);
seir_family_model!(SeirsvParameters, true);
