use crate::metrics::EpidemicMetrics;

/// Model state recorded at one simulation time.
///
/// The struct is `#[non_exhaustive]`, so counts can be added without
/// breaking code that reads it; it cannot be built with a struct literal
/// outside this crate. Compare its fields one by one instead.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct Observation<S> {
    /// Simulation time in days since the start of the simulation.
    pub time_days: f64,
    /// New infections between day zero and this time, in individuals; 0 at
    /// day zero. It is integrated with the compartments as
    /// `dC/dt = beta * S * I / N`, so in a model where people can be infected
    /// again it counts every infection, not every person.
    pub cumulative_infections: f64,
    /// Vaccinations given between day zero and this time, in doses; 0 at
    /// day zero and in runs without vaccination. It is integrated with the
    /// compartments as `dW/dt = nu * S`. Each dose counts once, so if a
    /// person can be vaccinated more than once this counts administrations,
    /// not people.
    pub cumulative_vaccinations: f64,
    /// Compartment values at that time.
    pub state: S,
}

/// Numerical health indicators collected over a whole simulation.
///
/// The struct is `#[non_exhaustive]`, so diagnostics can be added without
/// breaking code that reads it; it cannot be built with a struct literal
/// outside this crate.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct SimulationDiagnostics {
    /// Number of accepted integration steps.
    pub steps_executed: usize,
    /// Number of trial steps that error control rejected and repeated with a
    /// smaller step. Always 0 for a fixed-step run, which has no error
    /// control. Rejected steps count towards the step limit.
    pub rejected_steps: usize,
    /// Largest absolute difference, in individuals, between the total
    /// population after any accepted step and the initial population.
    pub maximum_absolute_population_drift: f64,
    /// Largest absolute population drift divided by the initial population.
    pub maximum_relative_population_drift: f64,
    /// Number of compartment values, over all accepted steps whether recorded
    /// or not and all observations interpolated between steps, that were
    /// negative but within the roundoff tolerance
    /// `64 * f64::EPSILON * max(N0, 1)`. Such values are reported unchanged
    /// in the trajectory, never clipped to zero.
    pub tolerated_negative_value_count: usize,
    /// Number of times a dose campaign ran out of susceptibles and stopped;
    /// 0 without a [`DoseSchedule`](crate::DoseSchedule).
    pub vaccination_depletions: usize,
    /// Day on which a dose campaign first ran out of susceptibles, if one
    /// did.
    pub first_vaccination_depletion_day: Option<f64>,
}

/// Complete outcome of a simulation.
#[derive(Debug, Clone, PartialEq)]
pub struct SimulationResult<S> {
    /// The initial observation at day zero followed by one observation per
    /// recorded integration step: every step by default, or every N-th step
    /// with [`SimulationSettings::with_record_every`](crate::SimulationSettings::with_record_every).
    /// For adaptive settings, one observation per recording interval instead.
    /// The last one is always the final state, at the requested duration.
    pub trajectory: Vec<Observation<S>>,
    /// Epidemiological metrics derived from the trajectory.
    pub metrics: EpidemicMetrics,
    /// Numerical diagnostics collected during integration.
    pub diagnostics: SimulationDiagnostics,
}
