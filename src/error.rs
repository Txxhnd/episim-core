use std::fmt;

/// Errors returned by simulation configuration and execution.
///
/// New variants may be added in later versions, so a `match` on this type
/// needs a wildcard arm.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SimulationError {
    /// An epidemiological parameter is non-finite or outside its valid range.
    InvalidParameter {
        /// Name of the rejected parameter.
        name: &'static str,
    },
    /// An initial compartment value is non-finite or negative.
    InvalidInitialState {
        /// Name of the rejected compartment.
        compartment: &'static str,
    },
    /// The total initial population is non-finite or not strictly positive.
    InvalidPopulation,
    /// The simulation duration is non-finite or not strictly positive.
    InvalidDuration,
    /// The integration timestep is non-finite or not strictly positive.
    InvalidTimeStep,
    /// The maximum number of integration steps is zero.
    InvalidMaximumSteps,
    /// The recording interval is zero, not finite and positive, or a step
    /// count was given to adaptive settings.
    InvalidRecordInterval,
    /// A tolerance of an adaptive run is not finite and strictly positive,
    /// or tolerances were set on settings that use a fixed step.
    InvalidTolerance,
    /// A transmission or vaccination schedule has a day that is not finite and
    /// positive (a vaccination schedule may also start on day 0), days that do
    /// not strictly increase, or a multiplier or rate that is not finite and
    /// non-negative.
    InvalidSchedule,
    /// A transmission or vaccination schedule changes on a day that is not a
    /// whole number of steps.
    ScheduleChangeOffStepGrid {
        /// The first change day that is off the step grid.
        day: f64,
    },
    /// The simulation requires more integration steps than the configured maximum.
    StepLimitExceeded,
    /// The timestep is too small to advance the floating-point simulation clock.
    TimeStepTooSmall,
    /// The timestep is too large for the solver to integrate these rates
    /// stably: the fastest rate at which the model can decay, multiplied by
    /// the step, exceeds 2.
    TimeStepTooLarge {
        /// Largest timestep in days that is accepted for the same parameters.
        max_step_days: f64,
    },
    /// A solver stage produced a non-finite intermediate value.
    NonFiniteIntermediate {
        /// Solver stage in which the non-finite value appeared.
        stage: &'static str,
    },
    /// An accepted integration step produced a non-finite compartment value.
    NonFiniteNumericalState {
        /// Name of the affected compartment.
        compartment: &'static str,
    },
    /// A compartment became negative beyond the roundoff tolerance.
    NegativeCompartment {
        /// Name of the affected compartment.
        compartment: &'static str,
    },
    /// The total population drifted beyond the conservation tolerance.
    PopulationConservationViolation,
    /// A derived metric is not representable as a finite value.
    MetricOverflow,
    /// Memory for the simulation trajectory could not be reserved.
    AllocationFailure,
    /// A vaccination schedule was given to a model without an immune
    /// compartment (SIS).
    VaccinationWithoutImmunity,
    /// Seasonal forcing was attached to fixed-step settings; it needs
    /// [`SimulationSettings::adaptive`](crate::SimulationSettings::adaptive)
    /// settings.
    SeasonalForcingNeedsAdaptiveStep,
    /// A dose schedule and a vaccination schedule were both attached to the
    /// same settings; a run takes one or the other.
    ConflictingVaccinationSchedules,
    /// A dose schedule was attached to fixed-step settings; it needs
    /// [`SimulationSettings::adaptive`](crate::SimulationSettings::adaptive)
    /// settings, whose error control finds the day the susceptibles run out.
    DosesNeedAdaptiveStep,
    /// A contact matrix has no rows, is not square, or has an entry that is
    /// not finite and non-negative.
    InvalidContactMatrix,
    /// Power iteration did not narrow the spectral radius of a contact
    /// matrix to its tolerance in 100,000 rounds. The radius certainly lies
    /// between `lower` and `upper`.
    SpectralRadiusNotConverged {
        /// Certified lower bound.
        lower: f64,
        /// Certified upper bound.
        upper: f64,
    },
    /// The grouped final-size system did not converge in 1,000 rounds.
    FinalSizeNotConverged,
    /// A grouped model was given fixed-step settings; grouped models need
    /// [`SimulationSettings::adaptive`](crate::SimulationSettings::adaptive)
    /// settings.
    GroupedModelNeedsAdaptiveStep,
    /// A grouped state's vectors do not all have one entry per group of the
    /// contact matrix.
    GroupCountMismatch,
    /// A dose schedule was given to a grouped model, which does not take
    /// one: doses per day across groups need an allocation rule.
    DoseScheduleNotSupported,
    /// The basic reproduction number of a grouped model,
    /// `beta * rho(C) / gamma`, could not be found to its tolerance, because
    /// the spectral radius of the contact matrix did not converge. It
    /// certainly lies between `lower` and `upper`.
    ReproductionNumberNotConverged {
        /// Certified lower bound.
        lower: f64,
        /// Certified upper bound.
        upper: f64,
    },
}

impl fmt::Display for SimulationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidParameter { name } => write!(f, "invalid parameter `{name}`"),
            Self::InvalidInitialState { compartment } => {
                write!(f, "invalid initial value for compartment `{compartment}`")
            }
            Self::InvalidPopulation => {
                f.write_str("total initial population must be finite and greater than zero")
            }
            Self::InvalidDuration => {
                f.write_str("simulation duration must be finite and greater than zero")
            }
            Self::InvalidTimeStep => f.write_str("timestep must be finite and greater than zero"),
            Self::InvalidMaximumSteps => f.write_str("maximum steps must be greater than zero"),
            Self::InvalidRecordInterval => {
                f.write_str("recording interval must be greater than zero")
            }
            Self::InvalidTolerance => f.write_str(
                "tolerances must be finite and greater than zero, and apply to adaptive settings only",
            ),
            Self::InvalidSchedule => f.write_str(
                "schedule days must be finite, positive (or zero for vaccination) and \
                 increasing, and multipliers and rates finite and non-negative",
            ),
            Self::ScheduleChangeOffStepGrid { day } => write!(
                f,
                "schedule change on day {day} is not a whole number of steps"
            ),
            Self::StepLimitExceeded => {
                f.write_str("required integration steps exceed the configured maximum")
            }
            Self::TimeStepTooSmall => {
                f.write_str("timestep is too small to advance the simulation clock")
            }
            Self::TimeStepTooLarge { max_step_days } => write!(
                f,
                "timestep is too large for stable integration; \
                 the largest accepted step for these rates is {max_step_days} days"
            ),
            Self::NonFiniteIntermediate { stage } => {
                write!(f, "non-finite intermediate value in solver stage `{stage}`")
            }
            Self::NonFiniteNumericalState { compartment } => {
                write!(f, "non-finite value in compartment `{compartment}`")
            }
            Self::NegativeCompartment { compartment } => {
                write!(
                    f,
                    "compartment `{compartment}` is negative beyond roundoff tolerance"
                )
            }
            Self::PopulationConservationViolation => {
                f.write_str("population drift exceeds the conservation tolerance")
            }
            Self::MetricOverflow => f.write_str("derived metric is not finite"),
            Self::AllocationFailure => f.write_str("failed to reserve memory for the trajectory"),
            Self::VaccinationWithoutImmunity => {
                f.write_str("vaccination needs a model with an immune compartment; SIS has none")
            }
            Self::SeasonalForcingNeedsAdaptiveStep => {
                f.write_str("seasonal forcing needs adaptive settings, not a fixed timestep")
            }
            Self::ConflictingVaccinationSchedules => f.write_str(
                "a run takes a dose schedule or a vaccination schedule, not both",
            ),
            Self::DosesNeedAdaptiveStep => {
                f.write_str("a dose schedule needs adaptive settings, not a fixed timestep")
            }
            Self::InvalidContactMatrix => f.write_str(
                "a contact matrix must be square, with finite, non-negative entries",
            ),
            Self::SpectralRadiusNotConverged { lower, upper } => write!(
                f,
                "the spectral radius did not converge; it lies between {lower} and {upper}"
            ),
            Self::FinalSizeNotConverged => {
                f.write_str("the grouped final-size equations did not converge")
            }
            Self::GroupedModelNeedsAdaptiveStep => {
                f.write_str("grouped models need adaptive settings, not a fixed timestep")
            }
            Self::GroupCountMismatch => {
                f.write_str("every vector of a grouped state needs one entry per group")
            }
            Self::DoseScheduleNotSupported => {
                f.write_str("grouped models take no dose schedule")
            }
            Self::ReproductionNumberNotConverged { lower, upper } => write!(
                f,
                "the basic reproduction number did not converge; it lies between {lower} and {upper}"
            ),
        }
    }
}

impl std::error::Error for SimulationError {}
