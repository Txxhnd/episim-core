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
pub(crate) mod seirv;
pub(crate) mod sir;
pub(crate) mod sirs;
pub(crate) mod sirv;
pub(crate) mod sis;

/// What a compartmental model contributes to the shared pipeline in
/// [`simulate`]. Implemented by each model's parameter type.
///
/// The state array holds the compartments followed by the cumulative
/// infection count, so `N` is one more than the number of compartments. Runs
/// that vaccinate also count the vaccinations; [`Counting`] adds that entry,
/// so that runs without vaccination do not pay for it.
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
    /// The compartments of `state` followed by a cumulative infection count of 0.
    fn to_array(state: &Self::State) -> [f64; N];
    /// The state held in the compartments of `values`.
    fn from_array(values: [f64; N]) -> Self::State;
    /// Whether the model has a recovered compartment that vaccination can
    /// move people into.
    const IMMUNE: bool = true;
    /// Whether the model vaccinates whatever the settings say: the vaccine
    /// models with vaccination at birth. Such runs count vaccinations too.
    fn vaccinates(&self) -> bool {
        false
    }
    /// The doses given per day in `values` (compartments first), for the
    /// cumulative vaccinations: `vaccination_rate` times the susceptibles,
    /// which every model holds first, plus the doses of a dose schedule,
    /// plus any vaccination at birth.
    fn vaccination_count_flow(
        &self,
        vaccination_rate: f64,
        doses_per_day: f64,
        _population: f64,
        values: &[f64],
    ) -> f64 {
        vaccination_rate * values[0] + doses_per_day
    }
    /// Derivative of the compartments and of the cumulative infections when
    /// the transmission rate is `beta`, a fraction `vaccination_rate` of
    /// susceptibles is vaccinated per day, and `doses_per_day` more doses go
    /// to susceptibles (0 without a dose schedule).
    fn derivative(
        &self,
        beta: f64,
        vaccination_rate: f64,
        doses_per_day: f64,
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

/// A model with one more array entry, the cumulative vaccinations, used only
/// for runs that vaccinate. `W` must be `N + 1`. Every model holds the
/// susceptibles in its first entry and computes its vaccination flow as
/// `vaccination_rate * susceptible`; the count integrates the same product.
/// The model's own entries are computed exactly as without the wrapper.
struct Counting<'a, const N: usize, M>(&'a M);

impl<const N: usize, const W: usize, M: Model<N>> Model<W> for Counting<'_, N, M> {
    type State = M::State;
    const COMPARTMENTS: &'static [&'static str] = M::COMPARTMENTS;
    const IMMUNE: bool = M::IMMUNE;

    fn vaccinates(&self) -> bool {
        self.0.vaccinates()
    }

    fn vaccination_count_flow(
        &self,
        vaccination_rate: f64,
        doses_per_day: f64,
        population: f64,
        values: &[f64],
    ) -> f64 {
        self.0
            .vaccination_count_flow(vaccination_rate, doses_per_day, population, values)
    }

    fn validate(&self) -> Result<(), SimulationError> {
        self.0.validate()
    }

    fn population(state: &Self::State) -> Result<f64, SimulationError> {
        M::population(state)
    }

    fn beta(&self) -> f64 {
        self.0.beta()
    }

    fn removal_rate(&self) -> f64 {
        self.0.removal_rate()
    }

    fn fastest_rate(&self, beta: f64) -> f64 {
        self.0.fastest_rate(beta)
    }

    fn to_array(state: &Self::State) -> [f64; W] {
        const { assert!(W == N + 1, "one more entry than the model") };
        let inner = M::to_array(state);
        std::array::from_fn(|i| if i < N { inner[i] } else { 0.0 })
    }

    fn from_array(values: [f64; W]) -> Self::State {
        M::from_array(std::array::from_fn(|i| values[i]))
    }

    fn derivative(
        &self,
        beta: f64,
        vaccination_rate: f64,
        doses_per_day: f64,
        population: f64,
        values: [f64; W],
    ) -> [f64; W] {
        let own: [f64; N] = std::array::from_fn(|i| values[i]);
        let inner = self
            .0
            .derivative(beta, vaccination_rate, doses_per_day, population, own);
        let vaccination_flow =
            self.0
                .vaccination_count_flow(vaccination_rate, doses_per_day, population, &own);
        std::array::from_fn(|i| if i < N { inner[i] } else { vaccination_flow })
    }

    fn infectious(state: &Self::State) -> f64 {
        M::infectious(state)
    }

    fn model_metrics(
        &self,
        metrics: &mut EpidemicMetrics,
        initial: &Self::State,
        population: f64,
        final_multiplier: f64,
        final_vaccination_rate: f64,
    ) {
        self.0.model_metrics(
            metrics,
            initial,
            population,
            final_multiplier,
            final_vaccination_rate,
        );
    }
}

/// Runs `model` with its own array, or, when the run vaccinates, with one
/// more entry that counts the vaccinations. `W` is `N + 1`.
pub(crate) fn simulate<const N: usize, const W: usize, M: Model<N>>(
    model: &M,
    initial_state: M::State,
    settings: SimulationSettings,
) -> Result<SimulationResult<M::State>, SimulationError> {
    if settings.vaccinates() || model.vaccinates() {
        run::<W, 2, _>(&Counting::<N, M>(model), initial_state, settings)
    } else {
        run::<N, 1, M>(model, initial_state, settings)
    }
}

/// Validates the inputs, applies the stability limit, integrates, and
/// derives the metrics for any model.
fn run<const N: usize, const COUNTS: usize, M: Model<N>>(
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
    let gives_doses = settings.gives_doses();
    let derivative = |multiplier: f64, vaccination_rate: f64, doses: f64, values: [f64; N]| {
        model.derivative(
            model.beta() * multiplier,
            vaccination_rate,
            doses,
            population,
            values,
        )
    };
    let output = match stepping {
        Stepping::Fixed(fixed) => run_simulation::<N, COUNTS, _, _, _>(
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
        Stepping::Adaptive(adaptive) => run_adaptive::<N, COUNTS, _, _, _>(
            M::to_array(&initial_state),
            population,
            &settings,
            adaptive,
            validation::largest_stable_step(limiting_rate),
            |time, multiplier, vaccination_rate, doses, values| {
                let multiplier = match forcing {
                    Some(forcing) => multiplier * forcing.multiplier_at(time),
                    None => multiplier,
                };
                derivative(multiplier, vaccination_rate, doses, values)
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
    // A forced model has no equilibrium to settle at, and the equilibrium
    // formulas assume a per-capita vaccination rate, not a number of doses.
    if forced || gives_doses {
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
pub(crate) fn estimate<const N: usize, const W: usize, M: Model<N>>(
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
    let run = simulate::<N, W, M>(model, initial_state, settings)?;
    let refined_run = simulate::<N, W, M>(model, initial_state, refined_settings)?;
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
