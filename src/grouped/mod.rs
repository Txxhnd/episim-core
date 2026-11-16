//! Grouped SIR and SEIR: the population split into groups that mix through
//! a [`ContactMatrix`]. Group counts come from data at run time, so these
//! models run on slices with their own adaptive solver
//! ([`adaptive::run_grouped_adaptive`]); the scalar models keep their
//! arrays.
//!
//! A grouped state vector is compartment-major: for SIR
//! `[S_0..S_G, I_0..I_G, R_0..R_G, C_0..C_G, W_0..W_G]`, for SEIR
//! `[S.., E.., I.., R.., C.., W..]`, where `C` and `W` are each group's
//! cumulative infections and vaccinations.

// Internal until the public grouped models (plan 039) call it; the tests in
// `evidence.rs` use all of it.
#![cfg_attr(not(test), allow(dead_code))]

pub(crate) mod adaptive;
#[cfg(test)]
mod evidence;
pub(crate) mod models;

use crate::contacts::{ContactMatrix, largest_row_sum};
use crate::error::SimulationError;
use crate::models::Model;
use crate::models::seir::SeirParameters;
use crate::settings::{SimulationSettings, Stepping};
use crate::validation;

/// The rates of a grouped model; `sigma` is `None` for SIR.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct GroupedRates {
    pub(crate) beta: f64,
    pub(crate) sigma: Option<f64>,
    pub(crate) gamma: f64,
}

impl GroupedRates {
    /// Compartments per group: 3 for SIR, 4 for SEIR.
    pub(crate) fn compartments(&self) -> usize {
        if self.sigma.is_some() { 4 } else { 3 }
    }

    /// Index of the infectious compartment.
    fn infectious(&self) -> usize {
        if self.sigma.is_some() { 2 } else { 1 }
    }

    /// The fastest rate for the adaptive step cap: the scalar model's
    /// formula at the largest force of infection, `beta * maxrow(C)` (no
    /// group is infected faster, since `I_j / N_j <= 1`), plus `gamma` for
    /// the coupled infected modes. A starting point measured by the
    /// evidence in `evidence.rs`, not derived.
    pub(crate) fn fastest_rate(&self, beta: f64, contacts: &ContactMatrix) -> f64 {
        let force = beta * largest_row_sum(contacts.entries(), contacts.groups());
        let scalar = match self.sigma {
            None => force.max(self.gamma),
            Some(sigma) => <SeirParameters as Model<5>>::fastest_rate(
                &SeirParameters {
                    beta_per_day: force,
                    sigma_per_day: sigma,
                    gamma_per_day: self.gamma,
                    mu_per_day: 0.0,
                },
                force,
            ),
        };
        scalar + self.gamma
    }
}

/// A grouped derivative with its precomputed data:
/// `scaled[i][j] = C[i][j] * (N_i / N_j)`, so that the infection flow into
/// group `i` is `beta * (S_i / N_i) * sum_j scaled[i][j] * I_j`, the same
/// operations as the scalar `beta * (S / N) * I` for one group with
/// `C = [[1]]`.
pub(crate) struct GroupedDerivative {
    pub(crate) rates: GroupedRates,
    pub(crate) groups: usize,
    pub(crate) populations: Vec<f64>,
    scaled: Vec<f64>,
}

impl GroupedDerivative {
    pub(crate) fn new(rates: GroupedRates, contacts: &ContactMatrix, populations: &[f64]) -> Self {
        let groups = contacts.groups();
        let entries = contacts.entries();
        let scaled = (0..groups * groups)
            .map(|k| {
                let (i, j) = (k / groups, k % groups);
                entries[k] * (populations[i] / populations[j])
            })
            .collect();
        Self {
            rates,
            groups,
            populations: populations.to_vec(),
            scaled,
        }
    }

    /// The slope of `values` when the transmission rate is `beta` and a
    /// fraction `vaccination_rate` of every group's susceptibles is
    /// vaccinated per day (moving to `R`).
    pub(crate) fn evaluate(
        &self,
        beta: f64,
        vaccination_rate: f64,
        values: &[f64],
        slope: &mut [f64],
    ) {
        let g = self.groups;
        let k = self.rates.compartments();
        let infected = &values[self.rates.infectious() * g..(self.rates.infectious() + 1) * g];
        for i in 0..g {
            let susceptible = values[i];
            let mut sum = 0.0;
            for (j, &infected_j) in infected.iter().enumerate() {
                sum += self.scaled[i * g + j] * infected_j;
            }
            let infection_flow = beta * (susceptible / self.populations[i]) * sum;
            let vaccination_flow = vaccination_rate * susceptible;
            match self.rates.sigma {
                None => {
                    let recovery_flow = self.rates.gamma * values[g + i];
                    slope[i] = -infection_flow - vaccination_flow;
                    slope[g + i] = infection_flow - recovery_flow;
                    slope[2 * g + i] = recovery_flow + vaccination_flow;
                }
                Some(sigma) => {
                    let progression_flow = sigma * values[g + i];
                    let recovery_flow = self.rates.gamma * values[2 * g + i];
                    slope[i] = -infection_flow - vaccination_flow;
                    slope[g + i] = infection_flow - progression_flow;
                    slope[2 * g + i] = progression_flow - recovery_flow;
                    slope[3 * g + i] = recovery_flow + vaccination_flow;
                }
            }
            slope[k * g + i] = infection_flow;
            slope[(k + 1) * g + i] = vaccination_flow;
        }
    }
}

/// Runs a grouped model adaptively from its compartments (compartment-major,
/// without the counts), with the transmission schedule, seasonal forcing and
/// vaccination schedule of `settings`. The step cap is `2 / fastest rate`,
/// with the rate of [`GroupedRates::fastest_rate`] at the largest
/// transmission rate in force, plus `1.25` times the largest vaccination
/// rate, as for the scalar models.
pub(crate) fn run_grouped(
    rates: GroupedRates,
    contacts: &ContactMatrix,
    compartments: &[f64],
    names: &[&'static str],
    settings: &SimulationSettings,
) -> Result<adaptive::GroupedOutput, SimulationError> {
    let Stepping::Adaptive(adaptive) = settings.stepping() else {
        return Err(SimulationError::GroupedModelNeedsAdaptiveStep);
    };
    // Doses per day across groups need an allocation rule, which is not
    // planned yet; refuse rather than ignore them.
    if settings.dose_schedule().is_some() {
        return Err(SimulationError::DoseScheduleNotSupported);
    }
    let g = contacts.groups();
    let k = rates.compartments();
    if compartments.len() != k * g {
        return Err(SimulationError::GroupCountMismatch);
    }
    let populations: Vec<f64> = (0..g)
        .map(|i| (0..k).map(|c| compartments[c * g + i]).sum())
        .collect();
    let derivative = GroupedDerivative::new(rates, contacts, &populations);
    let forcing = settings.seasonal_forcing().copied();
    let seasonal = forcing.map_or(1.0, |forcing| forcing.largest_multiplier());
    let fastest = rates.fastest_rate(
        rates.beta * settings.largest_multiplier() * seasonal,
        contacts,
    ) + 1.25 * settings.largest_vaccination_rate();
    let mut initial = compartments.to_vec();
    initial.resize((k + 2) * g, 0.0);
    adaptive::run_grouped_adaptive(
        &initial,
        k,
        names,
        &populations,
        settings,
        adaptive,
        validation::largest_stable_step(fastest),
        &|time, multiplier, vaccination_rate, values, slope| {
            let multiplier = match forcing {
                Some(forcing) => multiplier * forcing.multiplier_at(time),
                None => multiplier,
            };
            derivative.evaluate(rates.beta * multiplier, vaccination_rate, values, slope)
        },
    )
}
