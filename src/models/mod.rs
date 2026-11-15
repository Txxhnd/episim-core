use crate::accuracy::{RICHARDSON_FACTOR, StepErrorEstimate, estimate_step_error};
use crate::error::SimulationError;
use crate::metrics::{EpidemicMetrics, basic_reproduction_number, calculate_metrics};
use crate::result::SimulationResult;
use crate::schedule::SeasonalForcing;
use crate::settings::{SimulationSettings, Stepping};
use crate::simulation::adaptive::run_adaptive;
use crate::simulation::driver::run_simulation;
use crate::validation;

pub(crate) mod seir;
pub(crate) mod seirs;
pub(crate) mod sir;
pub(crate) mod sirs;
pub(crate) mod sis;

/// What a compartmental model contributes to the shared pipeline in
/// [`simulate`]. Implemented by each model's parameter type.
///
/// The state array holds the compartments followed by the cumulative
/// infection count and the cumulative vaccination count, so `N` is two more
/// than the number of compartments.
/// This trait is private: the public API stays one concrete function per model.
pub(crate) trait Model<const N: usize> {
    /// The public state type.
    type State: Copy;
    /// Compartment names in array order, used in errors.
    const COMPARTMENTS: &'static [&'static str];

    /// Rejects invalid parameters.
    fn validate(&self) -> Result<(), SimulationError>;
    /// Validates an initial state and returns the population it defines.
    fn population(state: &Self::State) -> Result<f64, SimulationError>;
    /// Transmission rate in inverse days.
    fn beta(&self) -> f64;
    /// The denominator of `R0 = beta / removal_rate`: the rate at which an
    /// infection stops producing new ones, counting deaths and, where there
    /// is an exposed compartment, the exposed who die before becoming
    /// infectious.
    fn removal_rate(&self) -> f64;
    /// Fastest rate at which any state of the model can decay when the
    /// transmission rate is `beta`; sets the stability limit.
    fn fastest_rate(&self, beta: f64) -> f64;
    /// The compartments of `state` followed by cumulative infection and
    /// vaccination counts of 0.
    fn to_array(state: &Self::State) -> [f64; N];
    /// The state held in the compartments of `values`.
    fn from_array(values: [f64; N]) -> Self::State;
    /// Whether the model has a recovered compartment that vaccination can
    /// move people into.
    const IMMUNE: bool = true;
    /// Derivative of the compartments and of the cumulative infections when
    /// the transmission rate is `beta` and a fraction `vaccination_rate` of
    /// susceptibles is vaccinated per day.
    fn derivative(
        &self,
        beta: f64,
        vaccination_rate: f64,
        population: f64,
        values: [f64; N],
    ) -> [f64; N];
    /// The infectious compartment, for the peak metrics.
    fn infectious(state: &Self::State) -> f64;
    /// Fills in the metrics that only some models report. `final_multiplier`
    /// and `final_vaccination_rate` are the transmission multiplier and the
    /// vaccination rate in force at the end of the run.
    fn model_metrics(
        &self,
        metrics: &mut EpidemicMetrics,
        initial: &Self::State,
        population: f64,
        final_multiplier: f64,
        final_vaccination_rate: f64,
    );
}

/// Fastest rate, per day, that any state of `model` can change at during a
/// run with `settings`: the stability limit compares it with the step.
///
/// Each step lies in one segment of each schedule, so the limit must hold
/// for the largest transmission rate in force during the run. Susceptibles
/// also leave at the vaccination rate, which adds to the fastest rate
/// 1.25 times: vaccination can move most of the population in one step,
/// and with the rate counted once, steps near the limit were accepted that
/// left a fifth of the susceptibles wrong (RK4 keeps 1/3 where the exact
/// decay keeps e^-2). Measured; see `tests/stability_evidence_tests.rs`.
///
/// A seasonal forcing multiplies the transmission rate by up to
/// `1 + amplitude`; without one the factor is exactly 1, so the limit is
/// unchanged.
fn limiting_rate<const N: usize, M: Model<N>>(model: &M, settings: &SimulationSettings) -> f64 {
    let seasonal = settings
        .seasonal_forcing()
        .map_or(1.0, SeasonalForcing::largest_multiplier);
    model.fastest_rate(model.beta() * settings.largest_multiplier() * seasonal)
        + 1.25 * settings.largest_vaccination_rate()
}

/// Validates the inputs, applies the stability limit, integrates, and
/// derives the metrics for any model.
pub(crate) fn simulate<const N: usize, M: Model<N>>(
    model: &M,
    initial_state: M::State,
    settings: SimulationSettings,
) -> Result<SimulationResult<M::State>, SimulationError> {
    model.validate()?;
    if !M::IMMUNE && settings.vaccinates() {
        return Err(SimulationError::VaccinationWithoutImmunity);
    }
    let population = M::population(&initial_state)?;
    let stepping = settings.stepping();
    let limiting_rate = limiting_rate(model, &settings);
    if let Stepping::Fixed(fixed) = stepping {
        // A duration shorter than the step is integrated in one shorter step.
        validation::stable_step(fixed.step_days.min(settings.duration_days()), limiting_rate)?;
    }
    // Checked now so that an unusable R0 is reported before any integration.
    basic_reproduction_number(model.beta(), model.removal_rate())?;

    let final_multiplier = settings.final_multiplier();
    let varies_transmission = settings.varies_transmission();
    let final_vaccination_rate = settings.final_vaccination_rate();
    let vaccinates = settings.vaccinates();
    let forcing = settings.seasonal_forcing().copied();
    let forced = settings.forced();
    let derivative = |multiplier: f64, vaccination_rate: f64, values: [f64; N]| {
        model.derivative(
            model.beta() * multiplier,
            vaccination_rate,
            population,
            values,
        )
    };
    let output = match stepping {
        Stepping::Fixed(fixed) => run_simulation(
            M::to_array(&initial_state),
            population,
            &settings,
            fixed,
            derivative,
            M::from_array,
            M::COMPARTMENTS,
        )?,
        // No timestep to reject: the solver chooses its steps, none longer
        // than the fixed-step stability limit allows. Only a seasonal
        // forcing depends on time; it is evaluated at each stage's time, and
        // not at all without one, so unforced runs are unchanged. (Fixed-step
        // settings cannot carry a forcing.)
        Stepping::Adaptive(adaptive) => run_adaptive(
            M::to_array(&initial_state),
            population,
            &settings,
            adaptive,
            validation::largest_stable_step(limiting_rate),
            |time, multiplier, vaccination_rate, values| {
                let multiplier = match forcing {
                    Some(forcing) => multiplier * forcing.multiplier_at(time),
                    None => multiplier,
                };
                derivative(multiplier, vaccination_rate, values)
            },
            M::from_array,
            M::COMPARTMENTS,
        )?,
    };
    let mut metrics = calculate_metrics(
        &output.trajectory,
        population,
        model.beta(),
        model.removal_rate(),
        M::infectious,
    )?;
    model.model_metrics(
        &mut metrics,
        &initial_state,
        population,
        final_multiplier,
        final_vaccination_rate,
    );
    // The final size equation assumes a constant transmission rate and no
    // way out of the susceptible compartment but infection.
    if varies_transmission || vaccinates || forced {
        metrics.final_size_fraction = None;
    }
    // A forced model has no equilibrium to settle at.
    if forced {
        metrics.endemic_prevalence = None;
    }
    Ok(SimulationResult {
        trajectory: output.trajectory,
        metrics,
        diagnostics: output.diagnostics,
    })
}

/// Runs [`simulate`] as configured and refined (a fixed step halved, or
/// adaptive tolerances divided by 32), and compares the two trajectories.
pub(crate) fn estimate<const N: usize, M: Model<N>>(
    model: &M,
    initial_state: M::State,
    settings: SimulationSettings,
) -> Result<StepErrorEstimate, SimulationError> {
    let refined_settings = settings.refined();
    let correction = match settings.stepping() {
        Stepping::Fixed(_) => RICHARDSON_FACTOR,
        // Tolerances 32 times tighter leave about 3% of the error, so the
        // difference between the runs is reported as it is.
        Stepping::Adaptive(_) => 1.0,
    };
    let run = simulate(model, initial_state, settings)?;
    let refined_run = simulate(model, initial_state, refined_settings)?;
    // The last array entry is the cumulative infection count, 0 in every
    // converted state; the comparison reads the recorded count separately.
    Ok(estimate_step_error(
        &run.trajectory,
        &refined_run.trajectory,
        M::population(&initial_state)?,
        M::to_array,
        correction,
    ))
}
