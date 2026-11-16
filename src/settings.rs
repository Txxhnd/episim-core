use crate::error::SimulationError;
use crate::schedule::{DoseSchedule, SeasonalForcing, TransmissionSchedule, VaccinationSchedule};

const DEFAULT_MAX_STEPS: usize = 1_000_000;

/// Validated simulation duration, step limit, optional transmission and
/// vaccination schedules, and how the run is integrated.
///
/// Settings are one of two kinds. [`SimulationSettings::new`] gives the
/// default, a fixed timestep integrated with classical RK4.
/// [`SimulationSettings::adaptive`] gives a solver that chooses its own
/// steps to hold an error tolerance and reports at a recording interval.
///
/// Settings are `Clone` but not `Copy`, because they can hold schedules.
/// Clone them to reuse them after passing them to a simulation.
#[derive(Debug, Clone, PartialEq)]
pub struct SimulationSettings {
    duration_days: f64,
    max_steps: usize,
    stepping: Stepping,
    transmission_schedule: Option<TransmissionSchedule>,
    vaccination_schedule: Option<VaccinationSchedule>,
    seasonal_forcing: Option<SeasonalForcing>,
    dose_schedule: Option<DoseSchedule>,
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

/// How an adaptive run records and how accurately it integrates.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct AdaptiveStep {
    /// Days between recorded observations.
    pub(crate) record_interval_days: f64,
    /// Tolerance as a fraction of each value.
    pub(crate) relative_tolerance: f64,
    /// Tolerance as a fraction of the initial population.
    pub(crate) absolute_tolerance_fraction: f64,
}

/// The two ways a run can be integrated.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Stepping {
    Fixed(FixedStep),
    Adaptive(AdaptiveStep),
}

const DEFAULT_RELATIVE_TOLERANCE: f64 = 1e-6;
/// Far below any count that matters, on purpose: a compartment that an
/// intervention takes down to a millionth of a person can regrow, and an
/// error made below the absolute tolerance regrows with it. With 1e-9 the
/// stability evidence found runs 6e-4 N off after a lockdown.
const DEFAULT_ABSOLUTE_TOLERANCE_FRACTION: f64 = 1e-15;
/// A step-error estimate reruns an adaptive run with both tolerances divided
/// by this.
const REFINEMENT: f64 = 32.0;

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
            stepping: Stepping::Fixed(FixedStep {
                step_days,
                record_every: 1,
                substeps: 1,
            }),
            transmission_schedule: None,
            vaccination_schedule: None,
            seasonal_forcing: None,
            dose_schedule: None,
        })
    }

    /// Creates settings for a run that chooses its own steps, with a
    /// duration and a recording interval, both in days.
    ///
    /// The trajectory holds the state at day zero, every
    /// `record_interval_days` after it, and the end of the run. Between
    /// those times the solver, an adaptive Dormand–Prince 5(4) method, takes
    /// steps as long as its error tolerances allow (see
    /// [`with_tolerances`](Self::with_tolerances)), but never longer than the
    /// stability limit a fixed-step run with the same rates would accept.
    /// Schedule changes may fall on any day: the solver stops exactly at each
    /// one.
    ///
    /// The maximum number of integration steps defaults to 1,000,000. It
    /// counts accepted and rejected steps together, and it also limits the
    /// number of recorded observations.
    ///
    /// # Errors
    ///
    /// Returns [`SimulationError::InvalidDuration`] or
    /// [`SimulationError::InvalidRecordInterval`] if the corresponding value
    /// is not finite and strictly positive.
    ///
    /// # Examples
    ///
    /// ```
    /// use episim_core::{SimulationSettings, SirParameters, SirState, simulate_sir};
    ///
    /// let parameters = SirParameters { beta_per_day: 0.3, gamma_per_day: 0.1, mu_per_day: 0.0 };
    /// let initial_state = SirState { susceptible: 990.0, infected: 10.0, recovered: 0.0 };
    /// // 160 days, one observation a day; no timestep to choose.
    /// let settings = SimulationSettings::adaptive(160.0, 1.0)?;
    /// assert_eq!(settings.step_days(), None);
    ///
    /// let result = simulate_sir(parameters, initial_state, settings)?;
    /// assert_eq!(result.trajectory.len(), 161);
    /// assert_eq!(result.trajectory[1].time_days, 1.0);
    /// # Ok::<(), episim_core::SimulationError>(())
    /// ```
    pub fn adaptive(
        duration_days: f64,
        record_interval_days: f64,
    ) -> Result<Self, SimulationError> {
        if !(duration_days.is_finite() && duration_days > 0.0) {
            return Err(SimulationError::InvalidDuration);
        }
        if !(record_interval_days.is_finite() && record_interval_days > 0.0) {
            return Err(SimulationError::InvalidRecordInterval);
        }
        Ok(Self {
            duration_days,
            max_steps: DEFAULT_MAX_STEPS,
            stepping: Stepping::Adaptive(AdaptiveStep {
                record_interval_days,
                relative_tolerance: DEFAULT_RELATIVE_TOLERANCE,
                absolute_tolerance_fraction: DEFAULT_ABSOLUTE_TOLERANCE_FRACTION,
            }),
            transmission_schedule: None,
            vaccination_schedule: None,
            seasonal_forcing: None,
            dose_schedule: None,
        })
    }

    /// Sets the error tolerances of an adaptive run. The defaults are `1e-6`
    /// and `1e-15`.
    ///
    /// `relative_tolerance` is a fraction of each value.
    /// `absolute_tolerance_fraction` is a fraction of the initial population
    /// `N`, so the absolute tolerance is `absolute_tolerance_fraction * N`
    /// people: the default `1e-15` is `1e-12` of a person in a population of
    /// 1,000. The solver holds its estimate of each step's error below
    /// `absolute + relative * |value|`.
    ///
    /// The absolute tolerance is the size below which a compartment is no
    /// longer tracked to the relative tolerance. The default is far below any
    /// count that matters because such a compartment can regrow: with an
    /// absolute tolerance of a millionth of a person, a lockdown that takes
    /// the infected below it leaves the outbreak that follows about 0.5% off.
    /// Raise it only if no compartment that falls that low can grow again.
    ///
    /// The error of the whole run is usually larger than the tolerances: for
    /// the reference SIR outbreak it is about 0.5 thousandths of a person at
    /// the defaults. Use the `estimate_*_step_error` functions to measure it.
    /// Tolerances looser than the defaults have not been validated.
    ///
    /// # Errors
    ///
    /// Returns [`SimulationError::InvalidTolerance`] unless both tolerances
    /// are finite and strictly positive, and the settings are adaptive.
    ///
    /// # Examples
    ///
    /// ```
    /// use episim_core::{SimulationError, SimulationSettings};
    ///
    /// let settings = SimulationSettings::adaptive(160.0, 1.0)?.with_tolerances(1e-8, 1e-11)?;
    /// assert_eq!(settings.relative_tolerance(), Some(1e-8));
    ///
    /// // Fixed-step settings have no tolerances.
    /// assert_eq!(
    ///     SimulationSettings::new(160.0, 0.25)?.with_tolerances(1e-8, 1e-11),
    ///     Err(SimulationError::InvalidTolerance)
    /// );
    /// # Ok::<(), SimulationError>(())
    /// ```
    pub fn with_tolerances(
        self,
        relative_tolerance: f64,
        absolute_tolerance_fraction: f64,
    ) -> Result<Self, SimulationError> {
        let valid = |tolerance: f64| tolerance.is_finite() && tolerance > 0.0;
        let Stepping::Adaptive(adaptive) = self.stepping else {
            return Err(SimulationError::InvalidTolerance);
        };
        if !(valid(relative_tolerance) && valid(absolute_tolerance_fraction)) {
            return Err(SimulationError::InvalidTolerance);
        }
        Ok(Self {
            stepping: Stepping::Adaptive(AdaptiveStep {
                relative_tolerance,
                absolute_tolerance_fraction,
                ..adaptive
            }),
            ..self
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
    /// Returns [`SimulationError::InvalidRecordInterval`] if `steps` is zero,
    /// or if the settings are adaptive: those record at an interval in days,
    /// given to [`SimulationSettings::adaptive`].
    pub fn with_record_every(self, steps: usize) -> Result<Self, SimulationError> {
        let Stepping::Fixed(fixed) = self.stepping else {
            return Err(SimulationError::InvalidRecordInterval);
        };
        if steps == 0 {
            return Err(SimulationError::InvalidRecordInterval);
        }
        Ok(Self {
            stepping: Stepping::Fixed(FixedStep {
                record_every: steps,
                ..fixed
            }),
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
        self.check_on_step_grid(schedule.changes())?;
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
        if self.dose_schedule.is_some() {
            return Err(SimulationError::ConflictingVaccinationSchedules);
        }
        self.check_on_step_grid(schedule.changes())?;
        Ok(Self {
            vaccination_schedule: Some(schedule),
            ..self
        })
    }

    /// Multiplies the transmission rate by `forcing` at every moment of the
    /// run: the solver evaluates it at the time of each of its stages. With a
    /// transmission schedule, the two multipliers multiply.
    ///
    /// The stability limit takes the largest multiplier, `1 + amplitude`
    /// times the largest scheduled one, so the solver's steps stay as short
    /// as at the peak of the season.
    ///
    /// Under forcing the run reports no `final_size_fraction` and no
    /// `endemic_prevalence`: the final size equation assumes a constant
    /// transmission rate, and a forced model has no equilibrium.
    /// `basic_reproduction_number` and `herd_immunity_threshold` keep their
    /// baseline values, which are the time averages; the threshold is not a
    /// guarantee of control throughout the seasonal cycle. With an amplitude
    /// of 0 the run is exactly the unforced one.
    ///
    /// # Errors
    ///
    /// Returns [`SimulationError::SeasonalForcingNeedsAdaptiveStep`] for
    /// settings with a fixed timestep: fixed-step forcing is not supported.
    ///
    /// # Examples
    ///
    /// ```
    /// use episim_core::{SeasonalForcing, SimulationError, SimulationSettings};
    ///
    /// let winter = SeasonalForcing::new(0.3, 365.0, 15.0)?;
    /// let settings = SimulationSettings::adaptive(3650.0, 1.0)?.with_seasonal_forcing(winter)?;
    /// assert_eq!(settings.seasonal_forcing(), Some(&winter));
    ///
    /// assert_eq!(
    ///     SimulationSettings::new(3650.0, 0.25)?.with_seasonal_forcing(winter),
    ///     Err(SimulationError::SeasonalForcingNeedsAdaptiveStep)
    /// );
    /// # Ok::<(), SimulationError>(())
    /// ```
    pub fn with_seasonal_forcing(self, forcing: SeasonalForcing) -> Result<Self, SimulationError> {
        let Stepping::Adaptive(_) = self.stepping else {
            return Err(SimulationError::SeasonalForcingNeedsAdaptiveStep);
        };
        Ok(Self {
            seasonal_forcing: Some(forcing),
            ..self
        })
    }

    /// The seasonal forcing, if one was attached.
    pub fn seasonal_forcing(&self) -> Option<&SeasonalForcing> {
        self.seasonal_forcing.as_ref()
    }

    /// Whether a seasonal forcing with an amplitude above 0 is attached.
    pub(crate) fn forced(&self) -> bool {
        self.seasonal_forcing
            .is_some_and(|forcing| forcing.amplitude() > 0.0)
    }

    /// Gives susceptibles the doses of `schedule` each day over the run,
    /// moving them to the recovered compartment (or, in the vaccine models,
    /// to the vaccinated one). The flow is constant, not a fraction of the
    /// susceptibles, so it would drive them below zero; instead the run
    /// stops the campaign exactly when they run out, and it stays stopped
    /// until the next change of the schedule. Every dose counts in the
    /// cumulative vaccinations. The diagnostics report how often and when
    /// a campaign ran out.
    ///
    /// As for the other schedules, every change must fall on the step grid
    /// of fixed-step settings; day 0 always does. SIS returns
    /// [`SimulationError::VaccinationWithoutImmunity`]. A run under a dose
    /// schedule reports no `final_size_fraction` and no
    /// `endemic_prevalence`.
    ///
    /// # Errors
    ///
    /// Returns [`SimulationError::ConflictingVaccinationSchedules`] if a
    /// vaccination schedule is attached, and
    /// [`SimulationError::ScheduleChangeOffStepGrid`] with the first day that
    /// is not a whole number of steps.
    ///
    /// # Examples
    ///
    /// ```
    /// use episim_core::{DoseSchedule, SimulationError, SimulationSettings, VaccinationSchedule};
    ///
    /// let campaign = DoseSchedule::new(&[(0.0, 20.0)])?;
    /// let settings = SimulationSettings::new(160.0, 0.25)?.with_dose_schedule(campaign.clone())?;
    /// assert_eq!(settings.dose_schedule(), Some(&campaign));
    ///
    /// let rate = VaccinationSchedule::new(&[(0.0, 0.01)])?;
    /// assert_eq!(
    ///     settings.with_vaccination_schedule(rate),
    ///     Err(SimulationError::ConflictingVaccinationSchedules)
    /// );
    /// # Ok::<(), SimulationError>(())
    /// ```
    pub fn with_dose_schedule(self, schedule: DoseSchedule) -> Result<Self, SimulationError> {
        if self.vaccination_schedule.is_some() {
            return Err(SimulationError::ConflictingVaccinationSchedules);
        }
        self.check_on_step_grid(schedule.changes())?;
        Ok(Self {
            dose_schedule: Some(schedule),
            ..self
        })
    }

    /// The dose schedule, if one was attached.
    pub fn dose_schedule(&self) -> Option<&DoseSchedule> {
        self.dose_schedule.as_ref()
    }

    /// The dose schedule's changes that take effect before the end of the run.
    fn dose_changes_in_run(&self) -> impl Iterator<Item = &(f64, f64)> {
        self.dose_schedule
            .iter()
            .flat_map(DoseSchedule::changes)
            .filter(|&&(day, _)| day < self.duration_days)
    }

    /// Whether any dose is given during the run.
    pub(crate) fn gives_doses(&self) -> bool {
        self.dose_changes_in_run().any(|&(_, doses)| doses > 0.0)
    }

    /// The doses per day for the step that starts at `start_index` steps,
    /// and the number of the dose schedule's segment it lies in (the count
    /// of changes in force), matched by step index as the other schedules.
    pub(crate) fn doses_for_step(&self, step_days: f64, start_index: usize) -> (usize, f64) {
        self.dose_schedule.as_ref().map_or((0, 0.0), |schedule| {
            let changes = schedule.changes();
            let segment = changes
                .partition_point(|&(day, _)| (day / step_days).round() <= start_index as f64);
            (
                segment,
                segment.checked_sub(1).map_or(0.0, |last| changes[last].1),
            )
        })
    }

    /// The doses per day in force on `day`, and the number of the dose
    /// schedule's segment it lies in.
    pub(crate) fn doses_at(&self, day: f64) -> (usize, f64) {
        self.dose_schedule.as_ref().map_or((0, 0.0), |schedule| {
            let changes = schedule.changes();
            let segment = changes.partition_point(|&(change_day, _)| {
                change_day - day <= 4.0 * f64::EPSILON * change_day
            });
            (segment, schedule.doses_at(day))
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
    pub(crate) fn multiplier_for_step(&self, step_days: f64, start_index: usize) -> f64 {
        self.transmission_schedule.as_ref().map_or(1.0, |schedule| {
            value_for_step(schedule.changes(), step_days, start_index, 1.0)
        })
    }

    /// Vaccination rate for the step that starts at `start_index` steps,
    /// matched by step index as in [`multiplier_for_step`](Self::multiplier_for_step).
    pub(crate) fn vaccination_rate_for_step(&self, step_days: f64, start_index: usize) -> f64 {
        self.vaccination_schedule.as_ref().map_or(0.0, |schedule| {
            value_for_step(schedule.changes(), step_days, start_index, 0.0)
        })
    }

    /// Transmission multiplier in force on `day`; 1 without a schedule.
    pub(crate) fn multiplier_at(&self, day: f64) -> f64 {
        self.transmission_schedule
            .as_ref()
            .map_or(1.0, |schedule| schedule.multiplier_at(day))
    }

    /// Vaccination rate in force on `day`; 0 without a schedule.
    pub(crate) fn vaccination_rate_at(&self, day: f64) -> f64 {
        self.vaccination_schedule
            .as_ref()
            .map_or(0.0, |schedule| schedule.rate_at(day))
    }

    /// The days strictly inside the run on which either schedule changes, in
    /// order and without repeats: where an adaptive run must stop.
    pub(crate) fn change_days_in_run(&self) -> Vec<f64> {
        let mut days: Vec<f64> = self
            .changes_in_run()
            .chain(self.vaccination_changes_in_run())
            .chain(self.dose_changes_in_run())
            .map(|&(day, _)| day)
            .filter(|&day| day > 0.0)
            .collect();
        days.sort_by(f64::total_cmp);
        days.dedup();
        days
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
        self.largest_vaccination_rate() > 0.0 || self.gives_doses()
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

    /// The same run integrated more finely, recording the same times, for a
    /// step-error estimate.
    ///
    /// A fixed-step run has every step actually taken split into two equal
    /// halves. The steps are split rather than the nominal step halved, so a
    /// final step shortened to the duration, or a single step shorter than
    /// the nominal one, is refined too. The step grid is unchanged, so the
    /// step limit, the recording interval and the schedule apply as before,
    /// to twice as many integration steps.
    ///
    /// An adaptive run has both tolerances divided by 32.
    pub(crate) fn refined(&self) -> Self {
        let stepping = match self.stepping {
            Stepping::Fixed(fixed) => Stepping::Fixed(FixedStep {
                substeps: fixed.substeps.saturating_mul(2),
                ..fixed
            }),
            Stepping::Adaptive(adaptive) => Stepping::Adaptive(AdaptiveStep {
                relative_tolerance: adaptive.relative_tolerance / REFINEMENT,
                absolute_tolerance_fraction: adaptive.absolute_tolerance_fraction / REFINEMENT,
                ..adaptive
            }),
        };
        Self {
            stepping,
            ..self.clone()
        }
    }

    /// How the run is integrated.
    pub(crate) fn stepping(&self) -> Stepping {
        self.stepping
    }

    /// Rejects the first change of a fixed-step run whose day is not a whole
    /// number of steps. An adaptive run stops at any day.
    fn check_on_step_grid(&self, changes: &[(f64, f64)]) -> Result<(), SimulationError> {
        match self.stepping {
            Stepping::Fixed(fixed) => check_on_step_grid(changes, fixed.step_days),
            Stepping::Adaptive(_) => Ok(()),
        }
    }

    /// Total simulation duration in days.
    pub fn duration_days(&self) -> f64 {
        self.duration_days
    }

    /// Fixed integration timestep in days. `None` for adaptive settings,
    /// which have no fixed step.
    pub fn step_days(&self) -> Option<f64> {
        match self.stepping {
            Stepping::Fixed(fixed) => Some(fixed.step_days),
            Stepping::Adaptive(_) => None,
        }
    }

    /// Maximum number of integration steps a simulation may execute.
    pub fn max_steps(&self) -> usize {
        self.max_steps
    }

    /// Number of integration steps between recorded observations. `None` for
    /// adaptive settings, which record at
    /// [`record_interval_days`](Self::record_interval_days).
    pub fn record_every(&self) -> Option<usize> {
        match self.stepping {
            Stepping::Fixed(fixed) => Some(fixed.record_every),
            Stepping::Adaptive(_) => None,
        }
    }

    /// Days between recorded observations of an adaptive run. `None` for
    /// fixed-step settings.
    pub fn record_interval_days(&self) -> Option<f64> {
        self.adaptive_step()
            .map(|adaptive| adaptive.record_interval_days)
    }

    /// Relative error tolerance of an adaptive run, a fraction of each
    /// value. `None` for fixed-step settings.
    pub fn relative_tolerance(&self) -> Option<f64> {
        self.adaptive_step()
            .map(|adaptive| adaptive.relative_tolerance)
    }

    /// Absolute error tolerance of an adaptive run, as a fraction of the
    /// initial population. `None` for fixed-step settings.
    pub fn absolute_tolerance_fraction(&self) -> Option<f64> {
        self.adaptive_step()
            .map(|adaptive| adaptive.absolute_tolerance_fraction)
    }

    fn adaptive_step(&self) -> Option<AdaptiveStep> {
        match self.stepping {
            Stepping::Fixed(_) => None,
            Stepping::Adaptive(adaptive) => Some(adaptive),
        }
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
