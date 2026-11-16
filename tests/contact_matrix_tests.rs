use episim_core::{ContactMatrix, SimulationError};

/// The evidence tests' deterministic generator.
struct Generator(u64);

impl Generator {
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn matrix(rows: &[&[f64]]) -> ContactMatrix {
    ContactMatrix::from_rows(&rows.iter().map(|row| row.to_vec()).collect::<Vec<_>>()).unwrap()
}

#[test]
fn contact_matrix_rejects_invalid_rows() {
    for rows in [
        vec![],
        vec![vec![1.0, 2.0, 3.0], vec![1.0, 2.0, 3.0]],
        vec![vec![1.0, 2.0], vec![1.0]],
        vec![vec![1.0, -0.1], vec![0.0, 1.0]],
        vec![vec![f64::NAN]],
        vec![vec![f64::INFINITY]],
    ] {
        assert_eq!(
            ContactMatrix::from_rows(&rows),
            Err(SimulationError::InvalidContactMatrix),
            "{rows:?}"
        );
    }
    let zero = ContactMatrix::from_rows(&[vec![0.0]]).unwrap();
    assert_eq!(zero.groups(), 1);
    assert_eq!(zero.spectral_radius(), Ok(0.0));
}

#[test]
fn spectral_radius_of_two_by_two_matrices_matches_the_quadratic_formula() {
    let mut generator = Generator(5);
    for _ in 0..1000 {
        let (a, b, c, d) = (
            generator.unit(),
            generator.unit(),
            generator.unit(),
            generator.unit(),
        );
        let exact = (a + d) / 2.0 + (((a - d) / 2.0).powi(2) + b * c).sqrt();
        let rho = matrix(&[&[a, b], &[c, d]]).spectral_radius().unwrap();
        assert!(
            ((rho - exact) / exact).abs() < 1e-9,
            "{rho} against {exact}"
        );
    }
}

#[test]
fn spectral_radius_of_special_matrices() {
    for n in 2..=20 {
        // A cyclic permutation: eigenvalues are the n-th roots of unity, all
        // of modulus 1, where plain power iteration never converges.
        let cyclic: Vec<Vec<f64>> = (0..n)
            .map(|i| (0..n).map(|j| f64::from(j == (i + 1) % n)).collect())
            .collect();
        let rho = ContactMatrix::from_rows(&cyclic)
            .unwrap()
            .spectral_radius()
            .unwrap();
        assert!((rho - 1.0).abs() < 1e-9, "cyclic {n}: {rho}");
        let twice: Vec<Vec<f64>> = (0..n)
            .map(|i| (0..n).map(|j| if i == j { 2.0 } else { 0.0 }).collect())
            .collect();
        assert_eq!(
            ContactMatrix::from_rows(&twice).unwrap().spectral_radius(),
            Ok(2.0)
        );
        let nilpotent: Vec<Vec<f64>> = (0..n)
            .map(|i| (0..n).map(|j| f64::from(j > i)).collect())
            .collect();
        assert_eq!(
            ContactMatrix::from_rows(&nilpotent)
                .unwrap()
                .spectral_radius(),
            Ok(0.0)
        );
        assert_eq!(
            ContactMatrix::from_rows(&vec![vec![0.0; n]; n])
                .unwrap()
                .spectral_radius(),
            Ok(0.0)
        );
    }
    // Block diagonal: the larger block's radius.
    let blocks = matrix(&[
        &[1.0, 2.0, 0.0, 0.0],
        &[3.0, 1.0, 0.0, 0.0],
        &[0.0, 0.0, 0.5, 0.5],
        &[0.0, 0.0, 0.5, 0.5],
    ]);
    let larger = 1.0 + 6.0_f64.sqrt();
    let rho = blocks.spectral_radius().unwrap();
    assert!(((rho - larger) / larger).abs() < 1e-9, "{rho}");
}

/// The design study's matrix (`design/028-group-structure.md`, Q2): two
/// blocks of nearly equal radius coupled at about 1e-9, where the second
/// eigenvalue is so close to the first that power iteration left a bracket
/// 1.74e-5 wide after 100,000 rounds. The error must carry certified
/// bounds, never the last iterate.
#[test]
fn spectral_radius_reports_bounds_when_it_does_not_converge() {
    let rows = vec![
        vec![
            0.786469769022849,
            0.5794073537722084,
            5.3215160711928e-10,
            7.593185890522323e-10,
        ],
        vec![
            0.26508783221390875,
            0.6730164446042189,
            4.321253269058745e-12,
            2.7873288730533632e-11,
        ],
        vec![
            3.397901174890905e-10,
            1.75985204102603e-10,
            0.926033941558006,
            0.22489026702341197,
        ],
        vec![
            1.4492790329014373e-10,
            5.643853824334488e-10,
            0.7389718445504663,
            0.29346613500646557,
        ],
    ];
    match ContactMatrix::from_rows(&rows).unwrap().spectral_radius() {
        Err(SimulationError::SpectralRadiusNotConverged { lower, upper }) => {
            // The study's bracket.
            assert!(lower <= 1.125718142183584 + 1e-9, "{lower}");
            assert!(upper >= 1.125737745397423 - 1e-9, "{upper}");
            assert!(upper - lower > 1e-10 * upper, "[{lower}, {upper}]");
        }
        other => panic!("expected no convergence, got {other:?}"),
    }
}
