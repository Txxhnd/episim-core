//! The public grouped SIR and SEIR models.

use crate::accuracy::StepErrorEstimate;
use crate::contacts::{ContactMatrix, grouped_final_size};
use crate::error::SimulationError;
use crate::grouped::adaptive::GroupedOutput;
use crate::grouped::{GroupedRates, run_grouped};
use crate::metrics::{EpidemicMetrics, herd_immunity_threshold};
use crate::result::SimulationDiagnostics;
use crate::settings::SimulationSettings;
use crate::validation;

/// Rate parameters of grouped SIR: SIR in a population split into groups
/// that mix through `contacts`.
///
/// The force of infection on group `i` is
/// `beta * sum_j C[i][j] * I_j / N_j`, where `C` is `contacts` and row `i` is
/// the person at risk; see [`ContactMatrix`]. With one group and `C = [[1]]`
/// it is [`SirParameters`](crate::SirParameters) without births and deaths.
#[derive(Debug, Clone, PartialEq)]
pub struct GroupedSirParameters {
    /// Transmission rate in inverse days; finite and non-negative.
    pub beta_per_day: f64,
    /// Recovery rate in inverse days; finite and strictly positive.
    pub gamma_per_day: f64,
    /// Contacts between the groups.
    pub contacts: ContactMatrix,
}

/// Rate parameters of grouped SEIR. As [`GroupedSirParameters`], with an
/// exposed compartment left at `sigma_per_day`.
#[derive(Debug, Clone, PartialEq)]
pub struct GroupedSeirParameters {
    /// Transmission rate in inverse days; finite and non-negative.
    pub beta_per_day: f64,
    /// Rate in inverse days at which the exposed become infectious; finite
    /// and strictly positive.
    pub sigma_per_day: f64,
    /// Recovery rate in inverse days; finite and strictly positive.
    pub gamma_per_day: f64,
    /// Contacts between the groups.
    pub contacts: ContactMatrix,
}

/// Compartments of grouped SIR, one entry per group in each vector.
#[derive(Debug, Clone, PartialEq)]
pub struct GroupedSirState {
    /// Susceptible individuals of each group.
    pub susceptible: Vec<f64>,
    /// Infectious individuals of each group.
    pub infected: Vec<f64>,
    /// Recovered individuals of each group.
    pub recovered: Vec<f64>,
}

/// Compartments of grouped SEIR, one entry per group in each vector.
#[derive(Debug, Clone, PartialEq)]
pub struct GroupedSeirState {
    /// Susceptible individuals of each group.
    pub susceptible: Vec<f64>,
    /// Exposed, not yet infectious individuals of each group.
    pub exposed: Vec<f64>,
    /// Infectious individuals of each group.
    pub infected: Vec<f64>,
    /// Recovered individuals of each group.
    pub recovered: Vec<f64>,
}

/// A grouped model's state recorded at one time.
///
/// The struct is `#[non_exhaustive]`, so it can be read but not built with a
/// struct literal outside this crate.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct GroupedObservation<S> {
    /// Simulation time in days since the start of the simulation.
    pub time_days: f64,
    /// New infections of each group between day zero and this time.
    pub cumulative_infections: Vec<f64>,
    /// Vaccinations given in each group between day zero and this time, in
    /// doses.
    pub cumulative_vaccinations: Vec<f64>,
    /// Compartment values at that time.
    pub state: S,
}

impl<S> GroupedObservation<S> {
    /// New infections in the whole population between day zero and this time.
    pub fn total_cumulative_infections(&self) -> f64 {
        self.cumulative_infections.iter().sum()
    }
}

/// Metrics of one group of a grouped run.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct GroupMetrics {
    /// Largest recorded infectious population of the group.
    pub peak_infectious: f64,
    /// Time in days of the group's earliest recorded peak (within roundoff).
    pub peak_infectious_time_days: f64,
    /// New infections of the group by the end, per head of the group.
    pub cumulative_incidence_fraction: f64,
    /// Fraction of the group newly infected by the time the epidemic is
    /// over, from the grouped final-size equations; `None` under a schedule
    /// that varies transmission or vaccinates, or under seasonal forcing.
    /// Exactly 0 for a group the infection cannot reach.
    pub final_size_fraction: Option<f64>,
}

/// The outcome of a grouped simulation.
#[derive(Debug, Clone, PartialEq)]
pub struct GroupedSimulationResult<S> {
    /// The initial observation and one per recording interval; the last is
    /// the final state.
    pub trajectory: Vec<GroupedObservation<S>>,
    /// Metrics of the whole population: `R0 = beta * rho(C) / gamma`, the
    /// herd-immunity threshold from it, the peak and incidence of the summed
    /// infected, and the total final size. `endemic_prevalence` is `None`.
    pub metrics: EpidemicMetrics,
    /// Metrics of each group.
    pub group_metrics: Vec<GroupMetrics>,
    /// Numerical diagnostics; the population drifts are the largest of any
    /// group's.
    pub diagnostics: SimulationDiagnostics,
}

/// Validates the vectors of a grouped state, compartment-major, and
/// returns them concatenated with each group's population.
fn grouped_compartments(
    vectors: &[(&'static str, &[f64])],
    groups: usize,
) -> Result<(Vec<f64>, Vec<f64>), SimulationError> {
    if vectors.iter().any(|(_, values)| values.len() != groups) {
        return Err(SimulationError::GroupCountMismatch);
    }
    for &(compartment, values) in vectors {
        if values
            .iter()
            .any(|value| !(value.is_finite() && *value >= 0.0))
        {
            return Err(SimulationError::InvalidInitialState { compartment });
        }
    }
    let populations: Vec<f64> = (0..groups)
        .map(|i| vectors.iter().map(|(_, values)| values[i]).sum())
        .collect();
    if populations
        .iter()
        .any(|population| !(population.is_finite() && *population > 0.0))
    {
        return Err(SimulationError::InvalidPopulation);
    }
    Ok((
        vectors
            .iter()
            .flat_map(|(_, values)| values.iter().copied())
            .collect(),
        populations,
    ))
}

/// `R0 = beta * rho(C) / removal`, or the bounds of `rho` scaled the same
/// way when it does not converge.
fn reproduction_number(
    beta: f64,
    removal: f64,
    contacts: &ContactMatrix,
) -> Result<f64, SimulationError> {
    match contacts.spectral_radius() {
        Ok(rho) => {
            let r0 = beta * rho / removal;
            if r0.is_finite() {
                Ok(r0)
            } else {
                Err(SimulationError::MetricOverflow)
            }
        }
        Err(SimulationError::SpectralRadiusNotConverged { lower, upper }) => {
            Err(SimulationError::ReproductionNumberNotConverged {
                lower: beta * lower / removal,
                upper: beta * upper / removal,
            })
        }
        Err(error) => Err(error),
    }
}

/// The metrics of a grouped run. `infectious` is the index of the infectious
/// compartment, `compartments` the number per group.
#[allow(clippy::too_many_arguments)]
fn grouped_metrics(
    output: &GroupedOutput,
    rates: GroupedRates,
    contacts: &ContactMatrix,
    populations: &[f64],
    initial: &[f64],
    r0: f64,
    settings: &SimulationSettings,
) -> Result<(EpidemicMetrics, Vec<GroupMetrics>), SimulationError> {
    let g = populations.len();
    let k = rates.compartments();
    let infectious = if rates.sigma.is_some() { 2 } else { 1 };
    let total_population: f64 = populations.iter().sum();
    let first_peak = |series: &dyn Fn(&[f64]) -> f64, population: f64| {
        let peak = output.states.iter().map(|s| series(s)).fold(0.0, f64::max);
        let tolerance = 64.0 * f64::EPSILON * population.max(1.0);
        let time = output
            .times
            .iter()
            .zip(&output.states)
            .find(|(_, s)| series(s) >= peak - tolerance)
            .map_or(0.0, |(t, _)| *t);
        (peak, time)
    };
    let last = output.states.last().expect("the initial state is recorded");
    // The final-size equations assume a constant transmission rate and no
    // way out of the susceptibles but infection.
    let final_sizes =
        if settings.varies_transmission() || settings.vaccinates() || settings.forced() {
            None
        } else {
            let seed: Vec<f64> = (0..g)
                .map(|i| {
                    let exposed = if rates.sigma.is_some() {
                        initial[g + i]
                    } else {
                        0.0
                    };
                    (initial[infectious * g + i] + exposed) / populations[i]
                })
                .collect();
            let susceptible: Vec<f64> = (0..g).map(|i| initial[i] / populations[i]).collect();
            Some(grouped_final_size(
                rates.beta / rates.gamma,
                contacts,
                &susceptible,
                &seed,
            )?)
        };
    let mut group_metrics = Vec::with_capacity(g);
    for i in 0..g {
        let (peak, time) = first_peak(&|s: &[f64]| s[infectious * g + i], populations[i]);
        group_metrics.push(GroupMetrics {
            peak_infectious: peak,
            peak_infectious_time_days: time,
            cumulative_incidence_fraction: last[k * g + i] / populations[i],
            final_size_fraction: final_sizes.as_ref().map(|z| z[i]),
        });
    }
    let (peak, time) = first_peak(
        &|s: &[f64]| s[infectious * g..(infectious + 1) * g].iter().sum(),
        total_population,
    );
    let infections: f64 = last[k * g..(k + 1) * g].iter().sum();
    let vaccinations: f64 = last[(k + 1) * g..(k + 2) * g].iter().sum();
    let metrics = EpidemicMetrics {
        basic_reproduction_number: r0,
        herd_immunity_threshold: Some(herd_immunity_threshold(r0)),
        peak_infectious: peak,
        peak_infectious_time_days: time,
        cumulative_infections_since_start: infections,
        cumulative_incidence_fraction: infections / total_population,
        cumulative_vaccinations: vaccinations,
        final_size_fraction: final_sizes
            .map(|z| (0..g).map(|i| z[i] * populations[i]).sum::<f64>() / total_population),
        endemic_prevalence: None,
        vaccinated_reproduction_number: None,
    };
    Ok((metrics, group_metrics))
}

/// Runs a grouped model and assembles its result.
fn simulate_grouped<S>(
    rates: GroupedRates,
    contacts: &ContactMatrix,
    vectors: &[(&'static str, &[f64])],
    names: &[&'static str],
    settings: &SimulationSettings,
    to_state: impl Fn(&[f64]) -> S,
) -> Result<GroupedSimulationResult<S>, SimulationError> {
    validation::non_negative_rate("beta_per_day", rates.beta)?;
    if let Some(sigma) = rates.sigma {
        validation::positive_rate("sigma_per_day", sigma)?;
    }
    validation::positive_rate("gamma_per_day", rates.gamma)?;
    let g = contacts.groups();
    let (initial, populations) = grouped_compartments(vectors, g)?;
    // Checked before any integration, as for the scalar models.
    let r0 = reproduction_number(rates.beta, rates.gamma, contacts)?;
    let output = run_grouped(rates, contacts, &initial, names, settings)?;
    let (metrics, group_metrics) = grouped_metrics(
        &output,
        rates,
        contacts,
        &populations,
        &initial,
        r0,
        settings,
    )?;
    let k = rates.compartments();
    let trajectory = output
        .times
        .iter()
        .zip(&output.states)
        .map(|(&time_days, values)| GroupedObservation {
            time_days,
            cumulative_infections: values[k * g..(k + 1) * g].to_vec(),
            cumulative_vaccinations: values[(k + 1) * g..(k + 2) * g].to_vec(),
            state: to_state(&values[..k * g]),
        })
        .collect();
    Ok(GroupedSimulationResult {
        trajectory,
        metrics,
        group_metrics,
        diagnostics: output.diagnostics,
    })
}

/// Runs a grouped model at its settings and with both tolerances divided by
/// 32, and compares every recorded value of every group.
fn estimate_grouped(
    rates: GroupedRates,
    contacts: &ContactMatrix,
    vectors: &[(&'static str, &[f64])],
    names: &[&'static str],
    settings: &SimulationSettings,
) -> Result<StepErrorEstimate, SimulationError> {
    let raw = |settings: &SimulationSettings| {
        simulate_grouped(rates, contacts, vectors, names, settings, |values| {
            values.to_vec()
        })
    };
    let run = raw(settings)?;
    let refined = raw(&settings.refined())?;
    let mut largest = 0.0_f64;
    for (a, b) in run.trajectory.iter().zip(&refined.trajectory) {
        let pairs = a
            .state
            .iter()
            .zip(&b.state)
            .chain(a.cumulative_infections.iter().zip(&b.cumulative_infections))
            .chain(
                a.cumulative_vaccinations
                    .iter()
                    .zip(&b.cumulative_vaccinations),
            );
        for (x, y) in pairs {
            largest = largest.max((x - y).abs());
        }
    }
    let population: f64 = grouped_compartments(vectors, contacts.groups())?
        .1
        .iter()
        .sum();
    Ok(StepErrorEstimate {
        max_absolute_error: largest,
        max_relative_error: largest / population,
    })
}

const SIR_NAMES: &[&str] = &["susceptible", "infected", "recovered"];
const SEIR_NAMES: &[&str] = &["susceptible", "exposed", "infected", "recovered"];

fn sir_rates(parameters: &GroupedSirParameters) -> GroupedRates {
    GroupedRates {
        beta: parameters.beta_per_day,
        sigma: None,
        gamma: parameters.gamma_per_day,
    }
}

fn seir_rates(parameters: &GroupedSeirParameters) -> GroupedRates {
    GroupedRates {
        beta: parameters.beta_per_day,
        sigma: Some(parameters.sigma_per_day),
        gamma: parameters.gamma_per_day,
    }
}

fn split(values: &[f64], parts: usize) -> Vec<Vec<f64>> {
    let g = values.len() / parts;
    (0..parts)
        .map(|p| values[p * g..(p + 1) * g].to_vec())
        .collect()
}

/// Simulates grouped SIR with the adaptive solver.
///
/// Each group `i` follows SIR with the force of infection
/// `lambda_i = beta * sum_j C[i][j] * I_j / N_j` (row `i` of `contacts` is
/// the person at risk), and keeps its population. A transmission schedule
/// and seasonal forcing multiply `beta`; a vaccination schedule vaccinates
/// the same fraction of every group's susceptibles. Grouped models need
/// [`SimulationSettings::adaptive`] settings.
///
/// # Errors
///
/// [`SimulationError::GroupedModelNeedsAdaptiveStep`] for fixed-step
/// settings, [`SimulationError::GroupCountMismatch`] if a state vector does
/// not have one entry per group, [`SimulationError::InvalidPopulation`] for
/// a group without people, [`SimulationError::ReproductionNumberNotConverged`]
/// if `rho(C)` cannot be found to its tolerance, and the errors of
/// [`simulate_sir`](crate::simulate_sir).
///
/// # Examples
///
/// ```
/// use episim_core::{
///     ContactMatrix, GroupedSirParameters, GroupedSirState, SimulationSettings,
///     simulate_grouped_sir,
/// };
///
/// // 2,000 children and 8,000 adults; row i is the person at risk.
/// let parameters = GroupedSirParameters {
///     beta_per_day: 0.2,
///     gamma_per_day: 0.1,
///     contacts: ContactMatrix::from_rows(&[vec![2.0, 0.5], vec![0.125, 1.0]])?,
/// };
/// let initial = GroupedSirState {
///     susceptible: vec![1_990.0, 8_000.0],
///     infected: vec![10.0, 0.0],
///     recovered: vec![0.0, 0.0],
/// };
/// let result = simulate_grouped_sir(&parameters, &initial, SimulationSettings::adaptive(365.0, 1.0)?)?;
/// let children = &result.group_metrics[0];
/// let adults = &result.group_metrics[1];
/// assert!(children.final_size_fraction.unwrap() > adults.final_size_fraction.unwrap());
/// # Ok::<(), episim_core::SimulationError>(())
/// ```
pub fn simulate_grouped_sir(
    parameters: &GroupedSirParameters,
    initial_state: &GroupedSirState,
    settings: SimulationSettings,
) -> Result<GroupedSimulationResult<GroupedSirState>, SimulationError> {
    let s = initial_state;
    simulate_grouped(
        sir_rates(parameters),
        &parameters.contacts,
        &[
            ("susceptible", &s.susceptible),
            ("infected", &s.infected),
            ("recovered", &s.recovered),
        ],
        SIR_NAMES,
        &settings,
        |values| {
            let [susceptible, infected, recovered]: [Vec<f64>; 3] =
                split(values, 3).try_into().expect("three compartments");
            GroupedSirState {
                susceptible,
                infected,
                recovered,
            }
        },
    )
}

/// Simulates grouped SEIR with the adaptive solver; as
/// [`simulate_grouped_sir`], with an exposed compartment.
///
/// # Errors
///
/// As [`simulate_grouped_sir`].
pub fn simulate_grouped_seir(
    parameters: &GroupedSeirParameters,
    initial_state: &GroupedSeirState,
    settings: SimulationSettings,
) -> Result<GroupedSimulationResult<GroupedSeirState>, SimulationError> {
    let s = initial_state;
    simulate_grouped(
        seir_rates(parameters),
        &parameters.contacts,
        &[
            ("susceptible", &s.susceptible),
            ("exposed", &s.exposed),
            ("infected", &s.infected),
            ("recovered", &s.recovered),
        ],
        SEIR_NAMES,
        &settings,
        |values| {
            let [susceptible, exposed, infected, recovered]: [Vec<f64>; 4] =
                split(values, 4).try_into().expect("four compartments");
            GroupedSeirState {
                susceptible,
                exposed,
                infected,
                recovered,
            }
        },
    )
}

/// Estimates the error that the solver introduces into
/// [`simulate_grouped_sir`]: the run is repeated with both tolerances
/// divided by 32, and the largest difference over every group's
/// compartments and counts at every recorded time is reported.
///
/// # Errors
///
/// Returns any [`SimulationError`] that [`simulate_grouped_sir`] returns for
/// either run.
pub fn estimate_grouped_sir_step_error(
    parameters: &GroupedSirParameters,
    initial_state: &GroupedSirState,
    settings: SimulationSettings,
) -> Result<StepErrorEstimate, SimulationError> {
    let s = initial_state;
    estimate_grouped(
        sir_rates(parameters),
        &parameters.contacts,
        &[
            ("susceptible", &s.susceptible),
            ("infected", &s.infected),
            ("recovered", &s.recovered),
        ],
        SIR_NAMES,
        &settings,
    )
}

/// Estimates the error that the solver introduces into
/// [`simulate_grouped_seir`], as [`estimate_grouped_sir_step_error`].
///
/// # Errors
///
/// Returns any [`SimulationError`] that [`simulate_grouped_seir`] returns for
/// either run.
pub fn estimate_grouped_seir_step_error(
    parameters: &GroupedSeirParameters,
    initial_state: &GroupedSeirState,
    settings: SimulationSettings,
) -> Result<StepErrorEstimate, SimulationError> {
    let s = initial_state;
    estimate_grouped(
        seir_rates(parameters),
        &parameters.contacts,
        &[
            ("susceptible", &s.susceptible),
            ("exposed", &s.exposed),
            ("infected", &s.infected),
            ("recovered", &s.recovered),
        ],
        SEIR_NAMES,
        &settings,
    )
}
