use crate::error::SimulationError;

/// A piecewise-constant multiplier on the transmission rate `beta`, for
/// interventions such as lockdowns and school closures, and for their end.
///
/// The multiplier is 1 until the first change. Each change sets a new
/// multiplier from its day on, so the transmission rate in force on day `t`
/// is `beta * multiplier_at(t)`. A multiplier below 1 models fewer contacts,
/// above 1 more. Attach a schedule to a run with
/// [`SimulationSettings::with_transmission_schedule`](crate::SimulationSettings::with_transmission_schedule).
///
/// # Examples
///
/// ```
/// use episim_core::TransmissionSchedule;
///
/// // Contacts at 40% from day 20, back to normal from day 50.
/// let lockdown = TransmissionSchedule::new(&[(20.0, 0.4), (50.0, 1.0)])?;
/// assert_eq!(lockdown.multiplier_at(10.0), 1.0);
/// assert_eq!(lockdown.multiplier_at(20.0), 0.4);
/// assert_eq!(lockdown.multiplier_at(60.0), 1.0);
/// # Ok::<(), episim_core::SimulationError>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct TransmissionSchedule {
    changes: Vec<(f64, f64)>,
}

impl TransmissionSchedule {
    /// Creates a schedule from `(day, multiplier)` changes.
    ///
    /// # Errors
    ///
    /// Returns [`SimulationError::InvalidSchedule`] unless every day is
    /// finite and greater than zero, the days strictly increase, and every
    /// multiplier is finite and non-negative.
    pub fn new(changes: &[(f64, f64)]) -> Result<Self, SimulationError> {
        let mut previous_day = 0.0;
        for &(day, multiplier) in changes {
            if !(day.is_finite()
                && day > previous_day
                && multiplier.is_finite()
                && multiplier >= 0.0)
            {
                return Err(SimulationError::InvalidSchedule);
            }
            previous_day = day;
        }
        Ok(Self {
            changes: changes.to_vec(),
        })
    }

    /// The multiplier in force on `day`: that of the latest change on or
    /// before `day`, or 1 before the first change. A change counts as on or
    /// before `day` within four units in the last place of the change day,
    /// the tolerance `with_transmission_schedule` allows for the step grid,
    /// so a recorded time such as `3 * 0.3 = 0.8999999999999999` reports the
    /// multiplier the run applied from day 0.9 on.
    ///
    /// Multiply the model-derived effective reproduction number of a state
    /// (for example
    /// [`SirParameters::effective_reproduction_number`](crate::SirParameters::effective_reproduction_number))
    /// by this value to get the effective reproduction number on that day.
    pub fn multiplier_at(&self, day: f64) -> f64 {
        value_at(&self.changes, day, 1.0)
    }

    /// The `(day, multiplier)` changes, in order.
    pub(crate) fn changes(&self) -> &[(f64, f64)] {
        &self.changes
    }
}

/// A piecewise-constant vaccination rate: the fraction of susceptibles
/// vaccinated per day, who move to the recovered compartment with lasting
/// (in SIR and SEIR) or waning (in SIRS and SEIRS) immunity.
///
/// The rate is 0 until the first change. Each change sets a new rate from its
/// day on, so `rate_at(t) * S` people a day are vaccinated on day `t`. Unlike
/// a [`TransmissionSchedule`], a change may fall on day 0, to vaccinate from
/// the start. Attach a schedule to a run with
/// [`SimulationSettings::with_vaccination_schedule`](crate::SimulationSettings::with_vaccination_schedule).
///
/// # Examples
///
/// ```
/// use episim_core::VaccinationSchedule;
///
/// // 1% of susceptibles a day from day 30, stopping on day 90.
/// let campaign = VaccinationSchedule::new(&[(30.0, 0.01), (90.0, 0.0)])?;
/// assert_eq!(campaign.rate_at(10.0), 0.0);
/// assert_eq!(campaign.rate_at(30.0), 0.01);
/// assert_eq!(campaign.rate_at(100.0), 0.0);
/// # Ok::<(), episim_core::SimulationError>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct VaccinationSchedule {
    changes: Vec<(f64, f64)>,
}

impl VaccinationSchedule {
    /// Creates a schedule from `(day, rate_per_day)` changes.
    ///
    /// # Errors
    ///
    /// Returns [`SimulationError::InvalidSchedule`] unless every day is
    /// finite and at least zero, the days strictly increase, and every rate
    /// is finite and non-negative.
    pub fn new(changes: &[(f64, f64)]) -> Result<Self, SimulationError> {
        let mut previous_day = None;
        for &(day, rate) in changes {
            let increasing = previous_day.is_none_or(|previous| day > previous);
            if !(day.is_finite() && day >= 0.0 && increasing && rate.is_finite() && rate >= 0.0) {
                return Err(SimulationError::InvalidSchedule);
            }
            previous_day = Some(day);
        }
        Ok(Self {
            changes: changes.to_vec(),
        })
    }

    /// The vaccination rate in force on `day`, per day: that of the latest
    /// change on or before `day`, or 0 before the first change. As for
    /// [`TransmissionSchedule::multiplier_at`], a change counts as on or
    /// before `day` within four units in the last place of the change day.
    pub fn rate_at(&self, day: f64) -> f64 {
        value_at(&self.changes, day, 0.0)
    }

    /// The `(day, rate)` changes, in order.
    pub(crate) fn changes(&self) -> &[(f64, f64)] {
        &self.changes
    }
}

/// The value of the latest change on or before `day`, within four ulps of the
/// change day, or `default` before the first change.
fn value_at(changes: &[(f64, f64)], day: f64, default: f64) -> f64 {
    let in_force = changes
        .partition_point(|&(change_day, _)| change_day - day <= 4.0 * f64::EPSILON * change_day);
    in_force
        .checked_sub(1)
        .map_or(default, |last| changes[last].1)
}
