use crate::accuracy::StepErrorEstimate;
use crate::error::SimulationError;
use crate::metrics::{
    EpidemicMetrics, basic_reproduction_number, effective_reproduction_number,
    herd_immunity_threshold,
};
use crate::models::sir::SirState;
use crate::models::{Model, estimate, simulate};
use crate::result::SimulationResult;
use crate::settings::SimulationSettings;
use crate::validation;

/// Rate parameters of the SIRS model, constant for the whole simulation.
///
/// The model uses [`SirState`] for its compartments. With
/// `omega_per_day = 0` it is the SIR model.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SirsParameters {
    /// Transmission rate in inverse days; must be finite and non-negative.
    pub beta_per_day: f64,
    /// Recovery rate in inverse days; must be finite and strictly positive.
    pub gamma_per_day: f64,
    /// Rate in inverse days at which recovered individuals lose their
    /// immunity and become susceptible again; must be finite and
    /// non-negative. `1 / omega_per_day` is the mean duration of immunity.
    pub omega_per_day: f64,
    /// Per-capita birth rate and death rate, per day; 0 for a closed
    /// population. Births enter the susceptible compartment at
    /// `mu_per_day * N`, and every compartment loses `mu_per_day` times its
    /// size per day, so the population stays constant.
    pub mu_per_day: f64,
}

impl SirsParameters {
    pub(crate) fn validate(&self) -> Result<(), SimulationError> {
        validation::non_negative_rate("beta_per_day", self.beta_per_day)?;
        validation::positive_rate("gamma_per_day", self.gamma_per_day)?;
        validation::non_negative_rate("omega_per_day", self.omega_per_day)?;
        validation::non_negative_rate("mu_per_day", self.mu_per_day)
    }

    /// Model-derived effective reproduction number in `state`: `R0 * S / N`,
    /// where `N` is the total of `state`.
    ///
    /// Because `dI/dt = gamma * I * (effective R - 1)`, the infected grow while
    /// it is above 1 and decline while it is below 1. As immunity wanes the
    /// susceptibles grow again, so it can rise back above 1; it tends to 1 as
    /// the model settles at its endemic equilibrium.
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

/// Simulates the deterministic SIRS model: with a fixed-step classical RK4
/// integrator, or, for [`SimulationSettings::adaptive`] settings, with a
/// solver that chooses its own steps.
///
/// The model is SIR with waning immunity: recovered individuals become
/// susceptible again at rate `omega`. It assumes a homogeneously
/// mixing population of constant size with constant parameters. Transmission is
/// frequency-dependent, with `N` fixed at the initial total population:
///
/// ```text
/// dS/dt = -beta * S * I / N + omega * R
/// dI/dt =  beta * S * I / N - gamma * I
/// dR/dt =  gamma * I - omega * R
/// ```
///
/// With `mu_per_day > 0`, births enter `S` at `mu * N` and every compartment
/// loses `mu` times its size per day, so `N` stays constant. Then
/// `R0 = beta / (gamma + mu)`, and the endemic equilibrium counts deaths as
/// well as waning.
///
/// With `R0 > 1` and `omega > 0` the epidemic does not end: after damped
/// waves it settles at an endemic equilibrium, whose infected fraction is
/// reported as `endemic_prevalence`. People can be infected more than once,
/// so `cumulative_infections_since_start` counts infections, not people.
/// There is no final size, so `final_size_fraction` is `None`.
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
/// use episim_core::{SimulationSettings, SirState, SirsParameters, simulate_sirs};
///
/// // Immunity lasts 100 days on average.
/// let parameters = SirsParameters { beta_per_day: 0.3, gamma_per_day: 0.1, omega_per_day: 0.01, mu_per_day: 0.0 };
/// let initial_state = SirState { susceptible: 990.0, infected: 10.0, recovered: 0.0 };
/// let result = simulate_sirs(parameters, initial_state, SimulationSettings::new(5000.0, 0.25)?)?;
///
/// // (1 - 1/R0) * omega / (omega + gamma) = (2/3) / 11 of the population stays infected.
/// let endemic = result.metrics.endemic_prevalence.unwrap();
/// assert!((endemic - 2.0 / 33.0).abs() < 1e-12);
/// let last = result.trajectory.last().unwrap();
/// assert!((last.state.infected / 1000.0 - endemic).abs() < 1e-6);
/// # Ok::<(), episim_core::SimulationError>(())
/// ```
pub fn simulate_sirs(
    parameters: SirsParameters,
    initial_state: SirState,
    settings: SimulationSettings,
) -> Result<SimulationResult<SirState>, SimulationError> {
    simulate::<4, 5, _>(&parameters, initial_state, settings)
}

/// Estimates the error that the timestep introduces into [`simulate_sirs`]
/// for the same arguments.
///
/// The simulation is run twice, once as given and once with every step it
/// takes split into two equal halves, and the two trajectories, cumulative infections included, are compared at
/// every recorded time. This costs about three times as much as one run. The
/// refined run takes twice as many steps; the step limit counts the steps of
/// the original run.
///
/// With [`SimulationSettings::adaptive`] settings the second run has both
/// tolerances divided by 32 instead, and the largest difference between the
/// two runs is reported as it is. Each of the two runs has its own step limit.
///
/// # Errors
///
/// Returns any [`SimulationError`] that [`simulate_sirs`] returns for either run.
pub fn estimate_sirs_step_error(
    parameters: SirsParameters,
    initial_state: SirState,
    settings: SimulationSettings,
) -> Result<StepErrorEstimate, SimulationError> {
    estimate::<4, 5, _>(&parameters, initial_state, settings)
}

impl Model<4> for SirsParameters {
    type State = SirState;
    const COMPARTMENTS: &'static [&'static str] = &["susceptible", "infected", "recovered"];

    fn validate(&self) -> Result<(), SimulationError> {
        SirsParameters::validate(self)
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
        // The sum of all three rates. max(beta + gamma, omega) is enough for
        // stability but accepts steps that leave a quarter of the population
        // wrong when omega is close to beta + gamma. Measured; see
        // `tests/stability_evidence_tests.rs`.
        // Deaths add mu to the outflow of the infected and of the recovered.
        beta_per_day + self.gamma_per_day + self.omega_per_day + 2.0 * self.mu_per_day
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
        let waning_flow = self.omega_per_day * recovered;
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
            waning_flow - infection_flow - vaccination_flow + mu * (population - susceptible),
            infection_flow - recovery_flow - mu * infected,
            recovery_flow + vaccination_flow - waning_flow - mu * recovered,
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
        _population: f64,
        final_multiplier: f64,
        final_vaccination_rate: f64,
    ) {
        let (gamma_per_day, omega_per_day) = (self.gamma_per_day, self.omega_per_day);
        let r0 = metrics.basic_reproduction_number;
        metrics.herd_immunity_threshold = Some(herd_immunity_threshold(r0));
        // At the endemic equilibrium S* = N / R0, and the recovered balance
        // omega * R* = gamma * I* + nu * S* with R* = N - S* - I* gives
        // I* / N = ((1 - 1/R0) * omega - nu / R0) / (omega + gamma). When that
        // is not positive, vaccination and waning hold the infection below
        // replacement and it dies out, so the prevalence is 0; so it is without
        // waning (omega = 0), and with nobody infected at the start it can
        // never take hold. R0 is scaled by the multiplier, and nu is the
        // vaccination rate, the run ends under. Without vaccination this is
        // bit for bit the formula of version 0.2.
        // Deaths empty the recovered compartment as waning does, so
        // omega + mu takes omega's place in that balance; R0 already counts
        // mu. With mu = 0 this is the same arithmetic as before.
        let loss = omega_per_day + self.mu_per_day;
        let effective_r0 = r0 * final_multiplier;
        let herd = herd_immunity_threshold(effective_r0);
        metrics.endemic_prevalence = Some(if initial.infected > 0.0 && herd > 0.0 {
            ((herd * loss - final_vaccination_rate / effective_r0) / (loss + gamma_per_day))
                .max(0.0)
        } else {
            0.0
        });
    }
}
