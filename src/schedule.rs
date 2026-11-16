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

/// A piecewise-constant number of vaccine doses given per day to
/// susceptibles: a campaign that delivers `doses_at(t)` doses a day, whatever
/// the number of susceptibles, until they run out.
///
/// The doses are 0 until the first change, and a change may fall on day 0.
/// The doses go to susceptibles only, which is the optimistic case: no dose
/// is wasted on people who are already immune. When the susceptibles run
/// out, the campaign stops exactly then, and stays stopped until the next
/// change of this schedule, even if births or waning immunity bring new
/// susceptibles. Attach a schedule with
/// [`SimulationSettings::with_dose_schedule`](crate::SimulationSettings::with_dose_schedule);
/// a run takes either a dose schedule or a
/// [`VaccinationSchedule`], not both.
///
/// # Examples
///
/// ```
/// use episim_core::DoseSchedule;
///
/// // 20 doses a day from day 10 to day 40.
/// let campaign = DoseSchedule::new(&[(10.0, 20.0), (40.0, 0.0)])?;
/// assert_eq!(campaign.doses_at(5.0), 0.0);
/// assert_eq!(campaign.doses_at(10.0), 20.0);
/// # Ok::<(), episim_core::SimulationError>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct DoseSchedule {
    changes: Vec<(f64, f64)>,
}

impl DoseSchedule {
    /// Creates a schedule from `(day, doses_per_day)` changes.
    ///
    /// # Errors
    ///
    /// Returns [`SimulationError::InvalidSchedule`] unless every day is
    /// finite and at least zero, the days strictly increase, and every number
    /// of doses is finite and non-negative.
    pub fn new(changes: &[(f64, f64)]) -> Result<Self, SimulationError> {
        let mut previous_day = None;
        for &(day, doses) in changes {
            let increasing = previous_day.is_none_or(|previous| day > previous);
            if !(day.is_finite() && day >= 0.0 && increasing && doses.is_finite() && doses >= 0.0) {
                return Err(SimulationError::InvalidSchedule);
            }
            previous_day = Some(day);
        }
        Ok(Self {
            changes: changes.to_vec(),
        })
    }

    /// The doses per day in force on `day`: those of the latest change on or
    /// before `day`, or 0 before the first change.
    pub fn doses_at(&self, day: f64) -> f64 {
        value_at(&self.changes, day, 0.0)
    }

    /// The `(day, doses)` changes, in order.
    pub(crate) fn changes(&self) -> &[(f64, f64)] {
        &self.changes
    }
}

/// A seasonal multiplier on the transmission rate `beta`,
/// `m(t) = 1 + amplitude * cos(2 pi (t - peak_day) / period_days)`, for
/// infections whose transmission rises and falls with the seasons.
///
/// Transmission is highest on `peak_day` and again every `period_days`
/// after it, at `1 + amplitude` times `beta`, and lowest half a period
/// later, at `1 - amplitude` times. With an amplitude of 1 it reaches 0
/// once a period. The multiplier averages 1 over a period, so `beta` is the
/// time-averaged transmission rate. With a transmission schedule, the two
/// multipliers multiply. Attach it with
/// [`SimulationSettings::with_seasonal_forcing`](crate::SimulationSettings::with_seasonal_forcing),
/// to adaptive settings only.
///
/// # Examples
///
/// ```
/// use episim_core::SeasonalForcing;
///
/// // Transmission 30% above average on day 15 of each year.
/// let winter = SeasonalForcing::new(0.3, 365.0, 15.0)?;
/// assert_eq!(winter.multiplier_at(15.0), 1.3);
/// assert_eq!(winter.multiplier_at(380.0), 1.3);
/// assert!((winter.multiplier_at(15.0 + 182.5) - 0.7).abs() < 1e-15);
/// # Ok::<(), episim_core::SimulationError>(())
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SeasonalForcing {
    amplitude: f64,
    period_days: f64,
    peak_day: f64,
}

impl SeasonalForcing {
    /// Creates a forcing with the given amplitude, period in days, and day
    /// of the highest transmission.
    ///
    /// # Errors
    ///
    /// Returns [`SimulationError::InvalidParameter`] with `name`
    /// `"amplitude"` unless the amplitude is in `[0, 1]` (1 included: a
    /// larger one would make transmission negative), `"period_days"` unless
    /// the period is finite and greater than zero, and `"peak_day"` unless
    /// the peak day is finite. The peak day may be negative.
    pub fn new(amplitude: f64, period_days: f64, peak_day: f64) -> Result<Self, SimulationError> {
        if !(0.0..=1.0).contains(&amplitude) {
            return Err(SimulationError::InvalidParameter { name: "amplitude" });
        }
        if !(period_days.is_finite() && period_days > 0.0) {
            return Err(SimulationError::InvalidParameter {
                name: "period_days",
            });
        }
        if !peak_day.is_finite() {
            return Err(SimulationError::InvalidParameter { name: "peak_day" });
        }
        Ok(Self {
            amplitude,
            period_days,
            peak_day,
        })
    }

    /// The amplitude, in `[0, 1]`.
    pub fn amplitude(&self) -> f64 {
        self.amplitude
    }

    /// The period in days.
    pub fn period_days(&self) -> f64 {
        self.period_days
    }

    /// The day of the highest transmission.
    pub fn peak_day(&self) -> f64 {
        self.peak_day
    }

    /// The multiplier on `day`. With an amplitude of 0 it is exactly 1.
    pub fn multiplier_at(&self, day: f64) -> f64 {
        1.0 + self.amplitude
            * (std::f64::consts::TAU * (day - self.peak_day) / self.period_days).cos()
    }

    /// The largest multiplier at any time, `1 + amplitude`.
    pub(crate) fn largest_multiplier(&self) -> f64 {
        1.0 + self.amplitude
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
