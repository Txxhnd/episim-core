use crate::error::SimulationError;
use crate::schedule::{TransmissionSchedule, VaccinationSchedule};

const DEFAULT_MAX_STEPS: usize = 1_000_000;

/// Validated simulation duration, fixed timestep, integration step limit,
/// recording interval, and optional transmission and vaccination schedules.
///
/// Settings are `Clone` but not `Copy`, because they can hold schedules.
/// Clone them to reuse them after passing them to a simulation.
#[derive(Debug, Clone, PartialEq)]
pub struct SimulationSettings {
    duration_days: f64,
    max_steps: usize,
    fixed: FixedStep,
    transmission_schedule: Option<TransmissionSchedule>,
    vaccination_schedule: Option<VaccinationSchedule>,
}

/// How a fixed-step run advances and records.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct FixedStep {
    /// Timestep in days.
    pub(crate) step_days: f64,
    /// Every this many steps one observation is recorded.
    pub(crate) record_every: usize,
    /// Number of equal RK4 substeps each step is integrated in; 1 except in
    /// the refined run of a step-error estimate.
    pub(crate) substeps: usize,
}

impl SimulationSettings {
    /// Creates settings with a duration and fixed timestep, both in days.
    ///
    /// The maximum number of integration steps defaults to 1,000,000, and
    /// every step is recorded.
    ///
    /// # Errors
    ///
    /// Returns [`SimulationError::InvalidDuration`] or
    /// [`SimulationError::InvalidTimeStep`] if the corresponding value is not
    /// finite and strictly positive.
    pub fn new(duration_days: f64, step_days: f64) -> Result<Self, SimulationError> {
        if !(duration_days.is_finite() && duration_days > 0.0) {
            return Err(SimulationError::InvalidDuration);
        }
        if !(step_days.is_finite() && step_days > 0.0) {
            return Err(SimulationError::InvalidTimeStep);
        }
        Ok(Self {
            duration_days,
            max_steps: DEFAULT_MAX_STEPS,
            fixed: FixedStep {
                step_days,
                record_every: 1,
                substeps: 1,
            },
            transmission_schedule: None,
            vaccination_schedule: None,
        })
    }

    /// Replaces the maximum number of integration steps.
    ///
    /// # Errors
    ///
    /// Returns [`SimulationError::InvalidMaximumSteps`] if `max_steps` is zero.
    pub fn with_max_steps(self, max_steps: usize) -> Result<Self, SimulationError> {
        if max_steps == 0 {
            return Err(SimulationError::InvalidMaximumSteps);
        }
        Ok(Self { max_steps, ..self })
    }

    /// Records only every `steps`-th integration step in the trajectory.
    ///
    /// The initial state and the final state are always recorded. Every step
    /// is still integrated and checked; this only reduces how many
    /// observations are stored. Peak metrics are read from the recorded
    /// observations, so a larger interval makes them coarser.
    ///
    /// # Errors
    ///
    /// Returns [`SimulationError::InvalidRecordInterval`] if `steps` is zero.
    pub fn with_record_every(self, steps: usize) -> Result<Self, SimulationError> {
        if steps == 0 {
            return Err(SimulationError::InvalidRecordInterval);
        }
        Ok(Self {
            fixed: FixedStep {
                record_every: steps,
                ..self.fixed
            },
            ..self
        })
    }

    /// Multiplies the transmission rate by `schedule` over the run.
    ///
    /// Every change must fall on the step grid: its day must be a whole
    /// number of steps, within four units in the last place. Then every step
    /// lies inside one segment of the schedule and keeps the solver's
    /// fourth-order accuracy. Changes on or after the end of the run have no
    /// effect.
    ///
    /// # Errors
    ///
    /// Returns [`SimulationError::ScheduleChangeOffStepGrid`] with the first
    /// day that is not a whole number of steps.
    ///
    /// # Examples
    ///
    /// ```
    /// use episim_core::{SimulationError, SimulationSettings, TransmissionSchedule};
    ///
    /// let lockdown = TransmissionSchedule::new(&[(20.0, 0.4), (50.0, 1.0)])?;
    /// let settings = SimulationSettings::new(160.0, 0.25)?.with_transmission_schedule(lockdown)?;
    /// assert!(settings.transmission_schedule().is_some());
    ///
    /// // A change at day 20.3 does not fall on a grid of quarter days.
    /// let off_grid = TransmissionSchedule::new(&[(20.3, 0.4)])?;
    /// assert_eq!(
    ///     SimulationSettings::new(160.0, 0.25)?.with_transmission_schedule(off_grid),
    ///     Err(SimulationError::ScheduleChangeOffStepGrid { day: 20.3 })
    /// );
    /// # Ok::<(), SimulationError>(())
    /// ```
    pub fn with_transmission_schedule(
        self,
        schedule: TransmissionSchedule,
    ) -> Result<Self, SimulationError> {
        check_on_step_grid(schedule.changes(), self.fixed.step_days)?;
        Ok(Self {
            transmission_schedule: Some(schedule),
            ..self
        })
    }

    /// Vaccinates susceptibles at the rates of `schedule` over the run:
    /// `rate * S` people a day move from the susceptible to the recovered
    /// compartment. Vaccination does not count as infection, so it does not
    /// add to the cumulative infections.
    ///
    /// As for [`with_transmission_schedule`](Self::with_transmission_schedule),
    /// every change must fall on the step grid; day 0 always does. Changes on
    /// or after the end of the run have no effect. The stability limit adds
    /// 1.25 times the largest vaccination rate in force during the run to the
    /// model's fastest rate, since susceptibles now also leave at that rate,
    /// and vaccination can move most of the population in a single step.
    ///
    /// SIS has no immune compartment: running it with a schedule that
    /// vaccinates during the run returns
    /// [`SimulationError::VaccinationWithoutImmunity`].
    ///
    /// # Errors
    ///
    /// Returns [`SimulationError::ScheduleChangeOffStepGrid`] with the first
    /// day that is not a whole number of steps.
    ///
    /// # Examples
    ///
    /// ```
    /// use episim_core::{SimulationError, SimulationSettings, VaccinationSchedule};
    ///
    /// // 1% of susceptibles a day from day 30.
    /// let campaign = VaccinationSchedule::new(&[(30.0, 0.01)])?;
    /// let settings = SimulationSettings::new(160.0, 0.25)?.with_vaccination_schedule(campaign)?;
    /// assert!(settings.vaccination_schedule().is_some());
    /// # Ok::<(), SimulationError>(())
    /// ```
    pub fn with_vaccination_schedule(
        self,
        schedule: VaccinationSchedule,
    ) -> Result<Self, SimulationError> {
        check_on_step_grid(schedule.changes(), self.fixed.step_days)?;
        Ok(Self {
            vaccination_schedule: Some(schedule),
            ..self
        })
    }

    /// The vaccination schedule, if one was attached.
    pub fn vaccination_schedule(&self) -> Option<&VaccinationSchedule> {
        self.vaccination_schedule.as_ref()
    }

    /// The transmission schedule, if one was attached.
    pub fn transmission_schedule(&self) -> Option<&TransmissionSchedule> {
        self.transmission_schedule.as_ref()
    }

    /// The schedule's changes that take effect before the end of the run.
    fn changes_in_run(&self) -> impl Iterator<Item = &(f64, f64)> {
        self.transmission_schedule
            .iter()
            .flat_map(TransmissionSchedule::changes)
            .filter(|&&(day, _)| day < self.duration_days)
    }

    /// The vaccination schedule's changes that take effect before the end of
    /// the run.
    fn vaccination_changes_in_run(&self) -> impl Iterator<Item = &(f64, f64)> {
        self.vaccination_schedule
            .iter()
            .flat_map(VaccinationSchedule::changes)
            .filter(|&&(day, _)| day < self.duration_days)
    }

    /// Multiplier for the step that starts at `start_index` steps. Changes
    /// are matched by step index, not by comparing times, so rounding in
    /// `index * step` cannot move a step into the wrong segment.
    pub(crate) fn multiplier_for_step(&self, start_index: usize) -> f64 {
        self.transmission_schedule.as_ref().map_or(1.0, |schedule| {
            value_for_step(schedule.changes(), self.fixed.step_days, start_index, 1.0)
        })
    }

    /// Vaccination rate for the step that starts at `start_index` steps,
    /// matched by step index as in [`multiplier_for_step`](Self::multiplier_for_step).
    pub(crate) fn vaccination_rate_for_step(&self, start_index: usize) -> f64 {
        self.vaccination_schedule.as_ref().map_or(0.0, |schedule| {
            value_for_step(schedule.changes(), self.fixed.step_days, start_index, 0.0)
        })
    }

    /// Largest vaccination rate in force at any time during the run, at least 0.
    pub(crate) fn largest_vaccination_rate(&self) -> f64 {
        self.vaccination_changes_in_run()
            .map(|&(_, rate)| rate)
            .fold(0.0, f64::max)
    }

    /// Vaccination rate in force at the end of the run.
    pub(crate) fn final_vaccination_rate(&self) -> f64 {
        self.vaccination_changes_in_run()
            .last()
            .map_or(0.0, |&(_, rate)| rate)
    }

    /// Whether anyone is vaccinated during the run. Unlike
    /// [`varies_transmission`](Self::varies_transmission), only changes before
    /// the end of the run count: a rate first in force afterwards changes
    /// nothing.
    pub(crate) fn vaccinates(&self) -> bool {
        self.largest_vaccination_rate() > 0.0
    }

    /// Largest multiplier in force at any time during the run, at least 1.
    pub(crate) fn largest_multiplier(&self) -> f64 {
        self.changes_in_run()
            .map(|&(_, multiplier)| multiplier)
            .fold(1.0, f64::max)
    }

    /// Multiplier in force at the end of the run.
    pub(crate) fn final_multiplier(&self) -> f64 {
        self.changes_in_run()
            .last()
            .map_or(1.0, |&(_, multiplier)| multiplier)
    }

    /// Whether the schedule sets any multiplier other than 1.
    pub(crate) fn varies_transmission(&self) -> bool {
        self.transmission_schedule
            .iter()
            .flat_map(TransmissionSchedule::changes)
            .any(|&(_, multiplier)| multiplier != 1.0)
    }

    /// The same run with every step actually taken split into two equal
    /// halves, recording the same times.
    ///
    /// The steps are split rather than the nominal step halved, so a final
    /// step shortened to the duration, or a single step shorter than the
    /// nominal one, is refined too. The step grid is unchanged, so the step
    /// limit, the recording interval and the schedule apply as before, to
    /// twice as many integration steps.
    pub(crate) fn halved(&self) -> Self {
        Self {
            fixed: FixedStep {
                substeps: self.fixed.substeps.saturating_mul(2),
                ..self.fixed
            },
            ..self.clone()
        }
    }

    /// The fixed step, recording interval and substeps of the run.
    pub(crate) fn fixed(&self) -> FixedStep {
        self.fixed
    }

    /// Total simulation duration in days.
    pub fn duration_days(&self) -> f64 {
        self.duration_days
    }

    /// Fixed integration timestep in days. `None` for settings that do not
    /// use a fixed step.
    pub fn step_days(&self) -> Option<f64> {
        Some(self.fixed.step_days)
    }

    /// Maximum number of integration steps a simulation may execute.
    pub fn max_steps(&self) -> usize {
        self.max_steps
    }

    /// Number of integration steps between recorded observations. `None` for
    /// settings that do not use a fixed step.
    pub fn record_every(&self) -> Option<usize> {
        Some(self.fixed.record_every)
    }
}

/// Rejects the first change whose day is not a whole number of steps, within
/// four units in the last place.
fn check_on_step_grid(changes: &[(f64, f64)], step_days: f64) -> Result<(), SimulationError> {
    for &(day, _) in changes {
        let on_grid = (day / step_days).round() * step_days;
        if (on_grid - day).abs() > 4.0 * f64::EPSILON * day {
            return Err(SimulationError::ScheduleChangeOffStepGrid { day });
        }
    }
    Ok(())
}

/// Value of a schedule for the step that starts at `start_index` steps, or
/// `default` before its first change.
fn value_for_step(changes: &[(f64, f64)], step_days: f64, start_index: usize, default: f64) -> f64 {
    // The days increase, so their step indices do too: a binary search
    // keeps a dense schedule from costing a scan per step.
    let in_force =
        changes.partition_point(|&(day, _)| (day / step_days).round() <= start_index as f64);
    in_force
        .checked_sub(1)
        .map_or(default, |last| changes[last].1)
}
