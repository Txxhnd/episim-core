use crate::error::SimulationError;

/// Relative width of the certified bracket at which the spectral radius is
/// accepted.
const RADIUS_TOLERANCE: f64 = 1e-10;
/// Power-iteration rounds allowed per irreducible block.
const RADIUS_ROUNDS: usize = 100_000;
/// Newton rounds allowed for the grouped final size.
// Used by the grouped models; until they exist, only by the tests here.
#[allow(dead_code)]
const FINAL_SIZE_ROUNDS: usize = 1_000;

/// Contacts between groups of a population, for models with group (for
/// example age) structure.
///
/// Entry `(i, j)` is the rate at which a person in group `i` meets people in
/// group `j`, relative to the scale the transmission rate `beta` sets: **row
/// `i` is the person at risk**. The force of infection on group `i` is
/// `beta * sum_j C[i][j] * I_j / N_j`. The matrix is used as given: it is not
/// normalised, and it need not be reciprocal (`C[i][j] N_i == C[j][i] N_j`).
/// Survey matrices often put the participant on the column; transpose such
/// a matrix before using it.
///
/// # Examples
///
/// ```
/// use episim_core::ContactMatrix;
///
/// // Children meet children at 2, adults at 0.5; adults meet children at
/// // 0.125 and adults at 1.
/// let contacts = ContactMatrix::from_rows(&[vec![2.0, 0.5], vec![0.125, 1.0]])?;
/// assert_eq!(contacts.groups(), 2);
/// assert_eq!(contacts.entry(0, 1), 0.5);
/// // The largest eigenvalue, (3 + sqrt(1 + 0.25)) / 2.
/// let rho = contacts.spectral_radius()?;
/// assert!((rho - (3.0 + 1.25f64.sqrt()) / 2.0).abs() < 1e-9);
/// # Ok::<(), episim_core::SimulationError>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct ContactMatrix {
    groups: usize,
    /// Row-major.
    entries: Vec<f64>,
}

impl ContactMatrix {
    /// Creates a contact matrix from its rows.
    ///
    /// # Errors
    ///
    /// Returns [`SimulationError::InvalidContactMatrix`] unless there is at
    /// least one row, every row has as many entries as there are rows, and
    /// every entry is finite and non-negative.
    pub fn from_rows(rows: &[Vec<f64>]) -> Result<Self, SimulationError> {
        let groups = rows.len();
        let valid = groups > 0
            && rows.iter().all(|row| {
                row.len() == groups && row.iter().all(|&entry| entry.is_finite() && entry >= 0.0)
            });
        if !valid {
            return Err(SimulationError::InvalidContactMatrix);
        }
        Ok(Self {
            groups,
            entries: rows.iter().flatten().copied().collect(),
        })
    }

    /// The number of groups.
    pub fn groups(&self) -> usize {
        self.groups
    }

    /// The entry in `row` and `column`.
    ///
    /// # Panics
    ///
    /// If `row` or `column` is not below [`groups`](Self::groups).
    pub fn entry(&self, row: usize, column: usize) -> f64 {
        assert!(
            row < self.groups && column < self.groups,
            "index out of range"
        );
        self.entries[row * self.groups + column]
    }

    /// The row-major entries.
    #[allow(dead_code)] // for the grouped models
    pub(crate) fn entries(&self) -> &[f64] {
        &self.entries
    }

    /// The spectral radius (largest eigenvalue) of the matrix, to a relative
    /// tolerance of `1e-10`. With grouped SIR, `R0 = beta * rho(C) / gamma`.
    ///
    /// It is found by power iteration on each strongly connected component,
    /// whose Collatz–Wielandt bounds certify the result. It is never the last
    /// value of an iteration that has not converged.
    ///
    /// # Errors
    ///
    /// Returns [`SimulationError::SpectralRadiusNotConverged`] with certified
    /// lower and upper bounds if 100,000 rounds do not reach the tolerance,
    /// which happens for matrices made of nearly separate blocks of nearly
    /// equal radius.
    pub fn spectral_radius(&self) -> Result<f64, SimulationError> {
        spectral_radius(&self.entries, self.groups)
    }
}

/// Largest row sum of a non-negative square matrix.
pub(crate) fn largest_row_sum(entries: &[f64], groups: usize) -> f64 {
    (0..groups)
        .map(|i| entries[i * groups..(i + 1) * groups].iter().sum::<f64>())
        .fold(0.0, f64::max)
}

/// Which groups `from` can reach along non-zero entries: `reach[i * n + j]`
/// when `i == j` or a chain of non-zero entries leads from `i` to `j`
/// (a boolean Floyd–Warshall closure).
fn reachability(entries: &[f64], groups: usize) -> Vec<bool> {
    let mut reach: Vec<bool> = (0..groups * groups)
        .map(|k| k / groups == k % groups || entries[k] > 0.0)
        .collect();
    for k in 0..groups {
        for i in 0..groups {
            if reach[i * groups + k] {
                for j in 0..groups {
                    if reach[k * groups + j] {
                        reach[i * groups + j] = true;
                    }
                }
            }
        }
    }
    reach
}

/// The spectral radius of a non-negative matrix, to `RADIUS_TOLERANCE`.
///
/// The radius of a non-negative matrix is the largest of the radii of its
/// strongly connected components, each irreducible. A single vertex has its
/// diagonal entry. For a larger component `B` with largest row sum `r`,
/// `P = B / r + I` is primitive, so power iteration on it converges even
/// when `B` is periodic, and for every positive `x` the ratios
/// `(P x)_i / x_i` bracket `rho(P)` (Collatz–Wielandt). Iteration stops when
/// the bracket is narrower than the tolerance times its upper end;
/// `rho(B) = r (rho(P) - 1)`.
pub(crate) fn spectral_radius(entries: &[f64], groups: usize) -> Result<f64, SimulationError> {
    let reach = reachability(entries, groups);
    let mut assigned = vec![false; groups];
    let (mut lower, mut upper, mut converged) = (0.0_f64, 0.0_f64, true);
    for start in 0..groups {
        if assigned[start] {
            continue;
        }
        let members: Vec<usize> = (0..groups)
            .filter(|&j| reach[start * groups + j] && reach[j * groups + start])
            .collect();
        for &member in &members {
            assigned[member] = true;
        }
        let (block_lower, block_upper, block_converged) = if members.len() == 1 {
            let diagonal = entries[start * groups + start];
            (diagonal, diagonal, true)
        } else {
            block_radius(entries, groups, &members)
        };
        lower = lower.max(block_lower);
        upper = upper.max(block_upper);
        converged &= block_converged;
    }
    if converged {
        Ok((lower + upper) / 2.0)
    } else {
        Err(SimulationError::SpectralRadiusNotConverged { lower, upper })
    }
}

/// The certified bracket of an irreducible block's radius, and whether it is
/// narrower than the tolerance.
fn block_radius(entries: &[f64], groups: usize, members: &[usize]) -> (f64, f64, bool) {
    let n = members.len();
    let block: Vec<f64> = members
        .iter()
        .flat_map(|&i| members.iter().map(move |&j| entries[i * groups + j]))
        .collect();
    let r = largest_row_sum(&block, n);
    let mut x = vec![1.0; n];
    let mut y = vec![0.0; n];
    let mut bracket = (0.0, f64::INFINITY);
    for _ in 0..RADIUS_ROUNDS {
        for i in 0..n {
            let mut sum = x[i];
            for j in 0..n {
                sum += block[i * n + j] / r * x[j];
            }
            y[i] = sum;
        }
        let (mut low, mut high) = (f64::INFINITY, 0.0_f64);
        for i in 0..n {
            let ratio = y[i] / x[i];
            low = low.min(ratio);
            high = high.max(ratio);
        }
        bracket = ((r * (low - 1.0)).max(0.0), r * (high - 1.0));
        if high - low <= RADIUS_TOLERANCE * high {
            return (bracket.0, bracket.1, true);
        }
        let largest = y.iter().copied().fold(0.0, f64::max);
        for i in 0..n {
            x[i] = y[i] / largest;
        }
    }
    (bracket.0, bracket.1, false)
}

/// The newly infected fraction of each group by the end of a grouped SIR
/// epidemic, `z_i = (S_i(0) - S_i(inf)) / N_i`, which solves
/// `z_i = s0_i (1 - exp(-r0_scale * sum_j C[i][j] (z_j + i0_j)))` with `s0_i`
/// and `i0_i` the initial susceptible and infected fractions of group `i`
/// and `r0_scale = beta / gamma`. It follows from
/// `d ln S_i / dt = -beta sum_j C[i][j] I_j / N_j` and `dR_j / dt = gamma I_j`.
///
/// Safeguards:
/// - A group that no seeded group can reach along non-zero entries (row `i`
///   is infected by column `j`) gets exactly 0: there the equation also has
///   a positive root, an outbreak that infection cannot start. The system is
///   solved on the reachable groups only.
/// - The map `g(z)` is increasing and concave, so the fixed-point iterate
///   `l <- g(l)` from 0 rises to the root and Newton's method from `s0`
///   stays above it. A Newton iterate is accepted only if it stays between
///   the two; otherwise the fixed-point step `u <- g(u)` is taken.
/// - It stops when an accepted Newton update moves no group by more than
///   four units in the last place of the largest fraction, and returns
///   [`SimulationError::FinalSizeNotConverged`] after 1,000 rounds.
#[allow(dead_code)] // for the grouped models
pub(crate) fn grouped_final_size(
    r0_scale: f64,
    contacts: &ContactMatrix,
    susceptible: &[f64],
    infected: &[f64],
) -> Result<Vec<f64>, SimulationError> {
    let groups = contacts.groups();
    let entries = contacts.entries();
    let reach = reachability(entries, groups);
    // Group i can be infected if some seeded group j reaches it: j infects
    // i through C[i][j] > 0, so i reaches j along the matrix's entries.
    let reachable: Vec<usize> = (0..groups)
        .filter(|&i| (0..groups).any(|j| infected[j] > 0.0 && reach[i * groups + j]))
        .collect();
    let mut result = vec![0.0; groups];
    if reachable.is_empty() {
        return Ok(result);
    }
    let n = reachable.len();
    // The exponent of group i; groups outside `reachable` keep z = 0 but may
    // still be seeded.
    let exponent = |z: &[f64], i: usize| {
        r0_scale
            * (0..groups)
                .map(|j| {
                    let zj = reachable.iter().position(|&k| k == j).map_or(0.0, |p| z[p]);
                    entries[reachable[i] * groups + j] * (zj + infected[j])
                })
                .sum::<f64>()
    };
    let s0: Vec<f64> = reachable.iter().map(|&i| susceptible[i]).collect();
    let g = |z: &[f64]| -> Vec<f64> {
        (0..n)
            .map(|i| -s0[i] * (-exponent(z, i)).exp_m1())
            .collect()
    };
    let mut lower = vec![0.0; n];
    let mut upper = s0.clone();
    for _ in 0..FINAL_SIZE_ROUNDS {
        lower = g(&lower);
        // Newton from `upper` on F(z) = z - g(z), with Jacobian
        // I - diag(s0 e^-x) K, where K[i][j] = r0_scale C[i][j].
        let mut jacobian = vec![0.0; n * n];
        let mut residual = vec![0.0; n];
        for i in 0..n {
            let x = exponent(&upper, i);
            residual[i] = upper[i] + s0[i] * (-x).exp_m1();
            let factor = s0[i] * (-x).exp() * r0_scale;
            for (p, &j) in reachable.iter().enumerate() {
                let identity = if p == i { 1.0 } else { 0.0 };
                jacobian[i * n + p] = identity - factor * entries[reachable[i] * groups + j];
            }
        }
        let delta = solve(&mut jacobian, &mut residual, n);
        let newton: Vec<f64> = (0..n).map(|i| upper[i] - delta[i]).collect();
        let accepted = newton.iter().all(|value| value.is_finite())
            && (0..n).all(|i| lower[i] <= newton[i] && newton[i] <= upper[i]);
        let next = if accepted { newton } else { g(&upper) };
        let largest = next.iter().copied().fold(0.0, f64::max);
        let change = (0..n)
            .map(|i| (next[i] - upper[i]).abs())
            .fold(0.0, f64::max);
        upper = next;
        if accepted && change <= 4.0 * f64::EPSILON * largest {
            for (p, &i) in reachable.iter().enumerate() {
                result[i] = upper[p];
            }
            return Ok(result);
        }
    }
    Err(SimulationError::FinalSizeNotConverged)
}

/// Solves `a x = b` by Gaussian elimination with partial pivoting; `a` and
/// `b` are overwritten.
fn solve(a: &mut [f64], b: &mut [f64], n: usize) -> Vec<f64> {
    for column in 0..n {
        let pivot = (column..n)
            .max_by(|&p, &q| a[p * n + column].abs().total_cmp(&a[q * n + column].abs()))
            .unwrap_or(column);
        if pivot != column {
            for k in 0..n {
                a.swap(pivot * n + k, column * n + k);
            }
            b.swap(pivot, column);
        }
        for row in column + 1..n {
            let factor = a[row * n + column] / a[column * n + column];
            for k in column..n {
                a[row * n + k] -= factor * a[column * n + k];
            }
            b[row] -= factor * b[column];
        }
    }
    let mut x = vec![0.0; n];
    for row in (0..n).rev() {
        let mut sum = b[row];
        for k in row + 1..n {
            sum -= a[row * n + k] * x[k];
        }
        x[row] = sum / a[row * n + row];
    }
    x
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::metrics::final_size_fraction;

    fn one_group(r0: f64, seed: f64) -> (f64, f64) {
        let contacts = ContactMatrix::from_rows(&[vec![1.0]]).unwrap();
        let grouped = grouped_final_size(r0, &contacts, &[1.0 - seed], &[seed]).unwrap()[0];
        let scalar = final_size_fraction(1.0 - seed, seed, 1.0, r0);
        (grouped, scalar)
    }

    #[test]
    fn one_group_equals_the_scalar_final_size() {
        for r0 in [1.001, 1.05, 1.5, 3.0, 10.0] {
            for seed in [1e-2, 1e-3] {
                let (grouped, scalar) = one_group(r0, seed);
                assert!(
                    (grouped - scalar).abs() < 1e-12,
                    "R0 {r0} seed {seed}: {grouped} against {scalar}"
                );
            }
        }
    }

    #[test]
    fn a_group_infection_cannot_reach_stays_at_zero() {
        let scalar = final_size_fraction(0.99, 0.01, 1.0, 3.0);
        // No mixing: the unseeded group has a positive root too, which an
        // unsafeguarded Newton from s0 would find.
        let separate = ContactMatrix::from_rows(&[vec![1.0, 0.0], vec![0.0, 1.0]]).unwrap();
        let z = grouped_final_size(3.0, &separate, &[0.99, 1.0], &[0.01, 0.0]).unwrap();
        assert_eq!(z[1], 0.0);
        assert!((z[0] - scalar).abs() < 1e-12);
        // Group 2 is infected by group 1 (row 2, column 1): reachable.
        let downstream = ContactMatrix::from_rows(&[vec![1.0, 0.0], vec![0.5, 1.0]]).unwrap();
        let z = grouped_final_size(3.0, &downstream, &[0.99, 1.0], &[0.01, 0.0]).unwrap();
        assert!(z[1] > 0.0);
        // Group 1 is infected by group 2, not the reverse: unreachable.
        let upstream = ContactMatrix::from_rows(&[vec![1.0, 0.5], vec![0.0, 1.0]]).unwrap();
        let z = grouped_final_size(3.0, &upstream, &[0.99, 1.0], &[0.01, 0.0]).unwrap();
        assert_eq!(z[1], 0.0);
        // Nobody infected anywhere: nothing happens.
        let z = grouped_final_size(3.0, &separate, &[1.0, 1.0], &[0.0, 0.0]).unwrap();
        assert_eq!(z, vec![0.0, 0.0]);
    }

    #[test]
    fn block_diagonal_and_proportionate_mixing_reduce_to_one_group() {
        let separate = ContactMatrix::from_rows(&[vec![1.0, 0.0], vec![0.0, 1.0]]).unwrap();
        let z = grouped_final_size(2.0, &separate, &[0.99, 0.98], &[0.01, 0.02]).unwrap();
        assert!((z[0] - final_size_fraction(0.99, 0.01, 1.0, 2.0)).abs() < 1e-12);
        assert!((z[1] - final_size_fraction(0.98, 0.02, 1.0, 2.0)).abs() < 1e-12);
        // Proportionate mixing, C[i][j] = N_j / N, identical fractions: every
        // group follows the scalar epidemic.
        let sizes = [100.0, 300.0, 250.0, 350.0];
        let rows: Vec<Vec<f64>> = (0..4)
            .map(|_| sizes.iter().map(|n| n / 1000.0).collect())
            .collect();
        let mixing = ContactMatrix::from_rows(&rows).unwrap();
        let z = grouped_final_size(2.5, &mixing, &[0.99; 4], &[0.01; 4]).unwrap();
        let scalar = final_size_fraction(0.99, 0.01, 1.0, 2.5);
        for value in z {
            assert!((value - scalar).abs() < 1e-12, "{value} against {scalar}");
        }
    }
}
