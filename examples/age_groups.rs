//! Grouped SIR with two age groups, and why the contact matrix's
//! orientation matters.
//!
//! Row `i` of a contact matrix is the person at risk: `C[i][j]` is how often
//! a person in group `i` meets people in group `j`. Here 2,000 children meet
//! children at 2 and adults at 0.5; 8,000 adults meet children at 0.125 and
//! adults at 1. The matrix is reciprocal for these sizes
//! (`2,000 * 0.5 == 8,000 * 0.125`) but not symmetric, so its transpose
//! describes a different population, and gives a different epidemic.
//!
//! ```sh
//! cargo run --example age_groups
//! ```

use episim_core::{
    ContactMatrix, GroupedSirParameters, GroupedSirState, SimulationError, SimulationSettings,
    simulate_grouped_sir,
};

fn main() -> Result<(), SimulationError> {
    let initial = GroupedSirState {
        susceptible: vec![1_990.0, 8_000.0],
        infected: vec![10.0, 0.0],
        recovered: vec![0.0, 0.0],
    };
    for (label, rows) in [
        ("as given  ", [vec![2.0, 0.5], vec![0.125, 1.0]]),
        ("transposed", [vec![2.0, 0.125], vec![0.5, 1.0]]),
    ] {
        let parameters = GroupedSirParameters {
            beta_per_day: 0.2,
            gamma_per_day: 0.1,
            contacts: ContactMatrix::from_rows(&rows)?,
        };
        let result = simulate_grouped_sir(
            &parameters,
            &initial,
            SimulationSettings::adaptive(365.0, 1.0)?,
        )?;
        let [children, adults] = [&result.group_metrics[0], &result.group_metrics[1]];
        println!(
            "{label}: R0 {:.2}; children peak {:.0} on day {}, final size {:.3}; adults peak {:.0} on day {}, final size {:.3}",
            result.metrics.basic_reproduction_number,
            children.peak_infectious,
            children.peak_infectious_time_days,
            children.final_size_fraction.unwrap_or(f64::NAN),
            adults.peak_infectious,
            adults.peak_infectious_time_days,
            adults.final_size_fraction.unwrap_or(f64::NAN),
        );
    }
    Ok(())
}
