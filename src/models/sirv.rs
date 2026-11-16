use crate::accuracy::StepErrorEstimate;
use crate::error::SimulationError;
use crate::metrics::{
    EpidemicMetrics, basic_reproduction_number, effective_reproduction_number, final_size_fraction,
    herd_immunity_threshold,
};
use crate::models::seir::SeirParameters;
use crate::models::{Model, estimate, simulate};
use crate::result::SimulationResult;
use crate::settings::SimulationSettings;
use crate::validation;

/// The rates the four vaccine models share. `sigma` is `None` for the models
/// without an exposed compartment; `omega` is 0 for those without waning
/// immunity after infection.
#[derive(Debug, Clone, Copy)]
pub(crate) struct VaccineRates {
    pub(crate) beta: f64,
    pub(crate) sigma: Option<f64>,
    pub(crate) gamma: f64,
    pub(crate) omega: f64,
    pub(crate) mu: f64,
    pub(crate) efficacy: f64,
    pub(crate) waning: f64,
    pub(crate) birth_coverage: f64,
}

impl VaccineRates {
    pub(crate) fn validate(&self, waning_immunity: bool) -> Result<(), SimulationError> {
        validation::non_negative_rate("beta_per_day", self.beta)?;
        if let Some(sigma) = self.sigma {
            validation::positive_rate("sigma_per_day", sigma)?;
        }
        validation::positive_rate("gamma_per_day", self.gamma)?;
        if waning_immunity {
            validation::non_negative_rate("omega_per_day", self.omega)?;
        }
        validation::non_negative_rate("mu_per_day", self.mu)?;
        if !(0.0..=1.0).contains(&self.efficacy) {
            return Err(SimulationError::InvalidParameter {
                name: "vaccine_efficacy",
            });
        }
        validation::non_negative_rate("vaccine_waning_per_day", self.waning)?;
        if !(0.0..=1.0).contains(&self.birth_coverage) {
            return Err(SimulationError::InvalidParameter {
                name: "birth_vaccination_coverage",
            });
        }
        Ok(())
    }

    /// The denominator of `R0`, as in SIR and SEIR: an infection ends by
    /// recovery or death, and only `sigma / (sigma + mu)` of the exposed live
    /// to become infectious. `R0` is that of a population without vaccine.
    pub(crate) fn removal_rate(&self) -> f64 {
        match self.sigma {
            None => self.gamma + self.mu,
            Some(sigma) => (self.gamma + self.mu) * (1.0 + self.mu / sigma),
        }
    }

    /// The fastest decay rate for the stability limit: the formula of the
    /// waning model (SIRS or SEIRS) with `omega + vaccine waning` in place of
    /// `omega`, because people whose vaccine protection wanes return to the
    /// susceptibles as people whose immunity wanes do. Without any waning and
    /// without births it is the SIR or SEIR formula. Measured, not derived:
    /// the evidence in `tests/stability_evidence_tests.rs` flags no run under
    /// it, but it does not guarantee that every accepted run stays positive.
    pub(crate) fn fastest_rate(&self, beta: f64) -> f64 {
        let omega = self.omega + self.waning;
        match self.sigma {
            None if omega == 0.0 && self.mu == 0.0 => beta.max(self.gamma),
            None => beta + self.gamma + omega + 2.0 * self.mu,
            Some(sigma) if omega == 0.0 && self.mu == 0.0 => {
                let seir = SeirParameters {
                    beta_per_day: beta,
                    sigma_per_day: sigma,
                    gamma_per_day: self.gamma,
                    mu_per_day: 0.0,
                };
                <SeirParameters as Model<5>>::fastest_rate(&seir, beta)
            }
            Some(sigma) => beta + sigma + self.gamma + omega + 3.0 * self.mu,
        }
    }

    /// The infected fraction at the endemic equilibrium under a constant
    /// vaccination rate `nu`, with `beta` and `R0` scaled by `multiplier`.
    ///
    /// With `a = 1 - efficacy` and `L = vaccine waning + mu`: `dI = 0` gives
    /// `s + a v = 1/R0`; `dV = 0` gives `v = nu s / (L + a beta x)`;
    /// `dR = 0` gives `r = gamma x / (omega + mu)`; with an exposed
    /// compartment `e = (gamma + mu) x / sigma`. Then `s + e + x + r + v = 1`
    /// is the quadratic
    /// `R0 k a beta x^2 + [a beta + R0 k (L + a nu) - R0 a beta] x + (L + nu - R0 (L + a nu)) = 0`
    /// with `k = 1 + gamma / (omega + mu)` (plus `(gamma + mu) / sigma`). The
    /// infection can invade exactly when the constant term is negative; then
    /// there is one positive root, computed in a form that stays accurate as
    /// the leading coefficient goes to 0. Otherwise the prevalence is 0.
    /// Needs `omega + mu > 0`. With vaccination at birth the equilibrium is
    /// found by [`endemic_by_bisection`](Self::endemic_by_bisection) instead.
    pub(crate) fn endemic_infected_fraction(&self, r0: f64, multiplier: f64, nu: f64) -> f64 {
        if self.birth_coverage > 0.0 && self.mu > 0.0 {
            return self.endemic_by_bisection(r0, multiplier, nu);
        }
        self.endemic_by_quadratic(r0, multiplier, nu)
    }

    /// The infected fraction at the endemic equilibrium when a fraction `p`
    /// of births is vaccinated: `dV = 0` gives
    /// `v = (p mu + nu s) / D` with `D = L + a beta x`, and `dI = 0` still
    /// gives `s + a v = 1/R0`, so `s = (1/R0 - a p mu / D) / (1 + a nu / D)`.
    /// The fraction `x` solves `g(x) = s + v + k x - 1 = 0` (the exposed and
    /// recovered fractions are those of the quadratic case); `g(0) < 0` is
    /// the condition for the infection to invade. Bisection to adjacent
    /// floating-point values, as for the final size; 0 when it cannot invade.
    pub(crate) fn endemic_by_bisection(&self, r0: f64, multiplier: f64, nu: f64) -> f64 {
        let (beta, r0) = (self.beta * multiplier, r0 * multiplier);
        let a = 1.0 - self.efficacy;
        let loss = self.waning + self.mu;
        let at_birth = self.birth_coverage * self.mu;
        let k = 1.0
            + self.gamma / (self.omega + self.mu)
            + self
                .sigma
                .map_or(0.0, |sigma| (self.gamma + self.mu) / sigma);
        let g = |x: f64| {
            let d = loss + a * beta * x;
            let s = (1.0 / r0 - a * at_birth / d) / (1.0 + a * nu / d);
            let v = (at_birth + nu * s) / d;
            s + v + k * x - 1.0
        };
        // A start that is not a number cannot invade either.
        let start = g(0.0);
        if start.is_nan() || start >= 0.0 {
            return 0.0;
        }
        let (mut low, mut high) = (0.0_f64, 1.0_f64);
        loop {
            let middle = low + (high - low) / 2.0;
            if middle <= low || middle >= high {
                break;
            }
            if g(middle) < 0.0 {
                low = middle;
            } else {
                high = middle;
            }
        }
        high
    }

    /// The quadratic case, without vaccination at birth.
    pub(crate) fn endemic_by_quadratic(&self, r0: f64, multiplier: f64, nu: f64) -> f64 {
        let (beta, r0) = (self.beta * multiplier, r0 * multiplier);
        let a = 1.0 - self.efficacy;
        let loss = self.waning + self.mu;
        let k = 1.0
            + self.gamma / (self.omega + self.mu)
            + self
                .sigma
                .map_or(0.0, |sigma| (self.gamma + self.mu) / sigma);
        let qa = r0 * k * a * beta;
        let qb = a * beta + r0 * k * (loss + a * nu) - r0 * a * beta;
        let qc = loss + nu - r0 * (loss + a * nu);
        if qc < 0.0 {
            -2.0 * qc / (qb + (qb * qb - 4.0 * qa * qc).sqrt())
        } else {
            0.0
        }
    }

    /// Fills in the metrics of a vaccine model; `seed` is the initial
    /// infected (and exposed), `vaccinated` the initial vaccinated.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn model_metrics(
        &self,
        metrics: &mut EpidemicMetrics,
        susceptible: f64,
        seed: f64,
        vaccinated: f64,
        population: f64,
        final_multiplier: f64,
        final_vaccination_rate: f64,
    ) {
        let r0 = metrics.basic_reproduction_number;
        metrics.herd_immunity_threshold = Some(herd_immunity_threshold(r0));
        // At the disease-free balance s + v = 1 and
        // dV = p mu + nu s - (omega_v + mu) v = 0 give
        // v* = (p mu + nu) / (omega_v + mu + nu). When nothing moves people
        // into or out of V, it keeps its initial share.
        let into_or_out = self.waning + self.mu + final_vaccination_rate;
        let balance = if into_or_out > 0.0 {
            (self.birth_coverage * self.mu + final_vaccination_rate) / into_or_out
        } else {
            vaccinated / population
        };
        metrics.vaccinated_reproduction_number =
            Some(r0 * final_multiplier * (1.0 - self.efficacy * balance));
        if self.omega + self.mu > 0.0 {
            metrics.endemic_prevalence = Some(if seed > 0.0 {
                self.endemic_infected_fraction(r0, final_multiplier, final_vaccination_rate)
            } else {
                0.0
            });
        } else if vaccinated == 0.0 && self.waning == 0.0 {
            // Then the vaccine plays no part (the pipeline reports no final
            // size when the run vaccinates), and the model is SIR or SEIR.
            metrics.final_size_fraction =
                Some(final_size_fraction(susceptible, seed, population, r0));
        }
    }
}

/// Rate parameters of the SIRV model: SIR with a vaccinated compartment `V`.
///
/// Vaccination (a [`VaccinationSchedule`](crate::VaccinationSchedule)) moves
/// susceptibles to `V`. The vaccine is *leaky*: a vaccinated person is
/// infected at `1 - vaccine_efficacy` times the rate of a susceptible one.
/// Vaccine protection wanes back to susceptible at `vaccine_waning_per_day`.
/// With an efficacy of 1 and no vaccine waning the model is
/// [`SirParameters`](crate::SirParameters) with vaccination, `V` taking the
/// place of the vaccinated part of `R`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SirvParameters {
    /// Transmission rate in inverse days; must be finite and non-negative.
    pub beta_per_day: f64,
    /// Recovery rate in inverse days; must be finite and strictly positive.
    pub gamma_per_day: f64,
    /// Per-capita birth rate and death rate, per day; 0 for a closed
    /// population. Births enter `S`, and every compartment, `V` included,
    /// loses `mu_per_day` times its size per day.
    pub mu_per_day: f64,
    /// Reduction in susceptibility from vaccination, in `[0, 1]`: 1 makes a
    /// vaccinated person immune, 0 leaves them as susceptible as before.
    pub vaccine_efficacy: f64,
    /// Rate in inverse days at which vaccinated people lose their
    /// protection and become susceptible again; finite and non-negative.
    pub vaccine_waning_per_day: f64,
    /// Fraction of births that enter `V`, vaccinated at birth, in `[0, 1]`;
    /// `0.0` for none. It has an effect only with `mu_per_day > 0`.
    pub birth_vaccination_coverage: f64,
}

/// Rate parameters of the SIRSV model: SIRS with a vaccinated compartment.
/// As [`SirvParameters`], with immunity after infection that wanes at
/// `omega_per_day`. With an efficacy of 1 and `vaccine_waning_per_day` equal
/// to `omega_per_day` it is [`SirsParameters`](crate::SirsParameters) with
/// vaccination.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SirsvParameters {
    /// Transmission rate in inverse days; must be finite and non-negative.
    pub beta_per_day: f64,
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

/// Compartments of the SIRV and SIRSV models, in individuals.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SirvState {
    /// Susceptible, unvaccinated individuals.
    pub susceptible: f64,
    /// Infectious individuals.
    pub infected: f64,
    /// Individuals immune after infection.
    pub recovered: f64,
    /// Vaccinated individuals, protected to the vaccine's efficacy.
    pub vaccinated: f64,
}

impl SirvState {
    pub(crate) fn initial_population(&self) -> Result<f64, SimulationError> {
        validation::initial_population(&[
            ("susceptible", self.susceptible),
            ("infected", self.infected),
            ("recovered", self.recovered),
            ("vaccinated", self.vaccinated),
        ])
    }
}

impl SirvParameters {
    pub(crate) fn rates(&self) -> VaccineRates {
        VaccineRates {
            beta: self.beta_per_day,
            sigma: None,
            gamma: self.gamma_per_day,
            omega: 0.0,
            mu: self.mu_per_day,
            efficacy: self.vaccine_efficacy,
            waning: self.vaccine_waning_per_day,
            birth_coverage: self.birth_vaccination_coverage,
        }
    }

    /// Model-derived effective reproduction number in `state`:
    /// `R0 * (S + (1 - efficacy) * V) / N`, where `N` is the total of
    /// `state`. The infected grow while it is above 1.
    ///
    /// # Errors
    ///
    /// As [`SirParameters::effective_reproduction_number`](crate::SirParameters::effective_reproduction_number).
    pub fn effective_reproduction_number(&self, state: &SirvState) -> Result<f64, SimulationError> {
        sir_family_effective(self.rates(), false, state)
    }
}

impl SirsvParameters {
    pub(crate) fn rates(&self) -> VaccineRates {
        VaccineRates {
            beta: self.beta_per_day,
            sigma: None,
            gamma: self.gamma_per_day,
            omega: self.omega_per_day,
            mu: self.mu_per_day,
            efficacy: self.vaccine_efficacy,
            waning: self.vaccine_waning_per_day,
            birth_coverage: self.birth_vaccination_coverage,
        }
    }

    /// Model-derived effective reproduction number in `state`, as
    /// [`SirvParameters::effective_reproduction_number`].
    ///
    /// # Errors
    ///
    /// As [`SirParameters::effective_reproduction_number`](crate::SirParameters::effective_reproduction_number).
    pub fn effective_reproduction_number(&self, state: &SirvState) -> Result<f64, SimulationError> {
        sir_family_effective(self.rates(), true, state)
    }
}

fn sir_family_effective(
    rates: VaccineRates,
    waning_immunity: bool,
    state: &SirvState,
) -> Result<f64, SimulationError> {
    rates.validate(waning_immunity)?;
    let r0 = basic_reproduction_number(rates.beta, rates.removal_rate())?;
    effective_reproduction_number(
        r0,
        state.susceptible + (1.0 - rates.efficacy) * state.vaccinated,
        state.susceptible + state.infected + state.recovered + state.vaccinated,
    )
}

/// Simulates the SIRV model: SIR with a vaccinated compartment and a leaky
/// vaccine. A [`VaccinationSchedule`](crate::VaccinationSchedule) moves
/// susceptibles to `V`:
///
/// ```text
/// dS/dt = mu (N - S) + omega_v V - beta S I / N - nu S
/// dV/dt = nu S - (1 - e) beta V I / N - (omega_v + mu) V
/// dI/dt = beta (S + (1 - e) V) I / N - (gamma + mu) I
/// dR/dt = gamma I - mu R
/// ```
///
/// with efficacy `e` and vaccine waning `omega_v`. `R0 = beta / (gamma + mu)`
/// is that of a population without vaccine. The cumulative infections count
/// infections of vaccinated people too.
///
/// # Errors
///
/// As [`simulate_sir`](crate::simulate_sir), and
/// [`SimulationError::InvalidParameter`] for an efficacy outside `[0, 1]`.
///
/// # Examples
///
/// ```
/// use episim_core::{
///     SimulationSettings, SirvParameters, SirvState, VaccinationSchedule, simulate_sirv,
/// };
///
/// // A vaccine that halves susceptibility, given to 2% of susceptibles a day.
/// let parameters = SirvParameters {
///     beta_per_day: 0.3,
///     gamma_per_day: 0.1,
///     mu_per_day: 0.0,
///     vaccine_efficacy: 0.5,
///     vaccine_waning_per_day: 0.0,
///     birth_vaccination_coverage: 0.0,
/// };
/// let initial_state = SirvState { susceptible: 990.0, infected: 10.0, recovered: 0.0, vaccinated: 0.0 };
/// let settings = SimulationSettings::new(160.0, 0.25)?
///     .with_vaccination_schedule(VaccinationSchedule::new(&[(0.0, 0.02)])?)?;
/// let result = simulate_sirv(parameters, initial_state, settings)?;
/// let last = result.trajectory.last().unwrap();
/// assert!(last.state.vaccinated > 0.0);
/// assert!(last.cumulative_vaccinations > last.state.vaccinated); // some were infected after
/// # Ok::<(), episim_core::SimulationError>(())
/// ```
pub fn simulate_sirv(
    parameters: SirvParameters,
    initial_state: SirvState,
    settings: SimulationSettings,
) -> Result<SimulationResult<SirvState>, SimulationError> {
    simulate::<5, 6, _>(&parameters, initial_state, settings)
}

/// Estimates the error that the timestep introduces into [`simulate_sirv`],
/// as [`estimate_sir_step_error`](crate::estimate_sir_step_error) does for SIR.
///
/// # Errors
///
/// Returns any [`SimulationError`] that [`simulate_sirv`] returns for either run.
pub fn estimate_sirv_step_error(
    parameters: SirvParameters,
    initial_state: SirvState,
    settings: SimulationSettings,
) -> Result<StepErrorEstimate, SimulationError> {
    estimate::<5, 6, _>(&parameters, initial_state, settings)
}

/// Simulates the SIRSV model: [`simulate_sirv`]'s model with immunity after
/// infection that wanes at `omega`, so `dS/dt` gains `omega R` and `dR/dt`
/// loses it. With `R0 > 1` it settles at an endemic equilibrium, reported
/// as `endemic_prevalence`.
///
/// # Errors
///
/// As [`simulate_sirv`].
pub fn simulate_sirsv(
    parameters: SirsvParameters,
    initial_state: SirvState,
    settings: SimulationSettings,
) -> Result<SimulationResult<SirvState>, SimulationError> {
    simulate::<5, 6, _>(&parameters, initial_state, settings)
}

/// Estimates the error that the timestep introduces into [`simulate_sirsv`].
///
/// # Errors
///
/// Returns any [`SimulationError`] that [`simulate_sirsv`] returns for either run.
pub fn estimate_sirsv_step_error(
    parameters: SirsvParameters,
    initial_state: SirvState,
    settings: SimulationSettings,
) -> Result<StepErrorEstimate, SimulationError> {
    estimate::<5, 6, _>(&parameters, initial_state, settings)
}

/// The derivative of `[S, I, R, V, C]`.
fn sir_family_derivative(
    rates: &VaccineRates,
    beta: f64,
    vaccination_rate: f64,
    doses_per_day: f64,
    population: f64,
    [susceptible, infected, recovered, vaccinated, _]: [f64; 5],
) -> [f64; 5] {
    // Dividing first avoids multiplying two large population values. The
    // susceptibles' infections are written as in SIR, so that with an
    // efficacy of 1 the arithmetic is SIR's.
    let infection_flow = beta * (susceptible / population) * infected;
    let vaccinated_infection_flow =
        (1.0 - rates.efficacy) * beta * (vaccinated / population) * infected;
    let infections = infection_flow + vaccinated_infection_flow;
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
        infections - recovery_flow - mu * infected,
        recovery_flow - waning_flow - mu * recovered,
        vaccination_flow - vaccinated_infection_flow - vaccine_waning_flow - mu * vaccinated
            + births_to_vaccinated,
        infections,
    ]
}

macro_rules! sir_family_model {
    ($parameters:ty, $waning_immunity:expr) => {
        impl Model<5> for $parameters {
            type State = SirvState;
            const COMPARTMENTS: &'static [&'static str] =
                &["susceptible", "infected", "recovered", "vaccinated"];

            fn validate(&self) -> Result<(), SimulationError> {
                self.rates().validate($waning_immunity)
            }

            fn population(state: &SirvState) -> Result<f64, SimulationError> {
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

            fn to_array(state: &SirvState) -> [f64; 5] {
                [
                    state.susceptible,
                    state.infected,
                    state.recovered,
                    state.vaccinated,
                    0.0,
                ]
            }

            fn from_array(
                [susceptible, infected, recovered, vaccinated, _]: [f64; 5],
            ) -> SirvState {
                SirvState {
                    susceptible,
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
                values: [f64; 5],
            ) -> [f64; 5] {
                sir_family_derivative(
                    &self.rates(),
                    beta_per_day,
                    vaccination_rate,
                    doses_per_day,
                    population,
                    values,
                )
            }

            fn infectious(state: &SirvState) -> f64 {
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
                initial: &SirvState,
                population: f64,
                final_multiplier: f64,
                final_vaccination_rate: f64,
            ) {
                self.rates().model_metrics(
                    metrics,
                    initial.susceptible,
                    initial.infected,
                    initial.vaccinated,
                    population,
                    final_multiplier,
                    final_vaccination_rate,
                );
            }
        }
    };
}

sir_family_model!(SirvParameters, false);
sir_family_model!(SirsvParameters, true);

#[cfg(test)]
mod tests {
    use super::*;

    /// Without vaccination at birth, the bisection finds the quadratic's root.
    #[test]
    fn bisection_without_birth_vaccination_finds_the_quadratic_root() {
        let cases = [
            (None, 0.6, 0.01, 0.005, 0.0),
            (None, 0.9, 0.002, 0.01, 0.0),
            (None, 0.0, 0.05, 0.02, 0.0),
            (None, 1.0, 0.01, 0.005, 0.0),
            (Some(0.2), 0.6, 0.01, 0.005, 0.0),
            (Some(0.2), 0.95, 0.001, 0.002, 0.0),
            (None, 0.9, 1.0 / 3650.0, 0.0002, 1.0 / (50.0 * 365.0)),
        ];
        for (sigma, efficacy, waning, nu, mu) in cases {
            let rates = VaccineRates {
                beta: 0.5,
                sigma,
                gamma: 0.1,
                omega: if mu > 0.0 { 0.0 } else { 0.01 },
                mu,
                efficacy,
                waning,
                birth_coverage: 0.0,
            };
            let r0 = rates.beta / rates.removal_rate();
            let quadratic = rates.endemic_by_quadratic(r0, 1.0, nu);
            let bisection = rates.endemic_by_bisection(r0, 1.0, nu);
            assert!(quadratic > 0.0);
            assert!(
                (quadratic - bisection).abs() < 1e-14,
                "{quadratic} against {bisection}"
            );
        }
    }
}
