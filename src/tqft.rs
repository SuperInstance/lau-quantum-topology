//! TQFT (Topological Quantum Field Theory) axioms.
//!
//! Implements 2D and 3D TQFT functors following Atiyah's axioms.
//! A d-dimensional TQFT is a symmetric monoidal functor:
//!   Z: Bord_d → Vect_C
//!
//! from the category of d-dimensional cobordisms to complex vector spaces.

use serde::{Serialize, Deserialize};

/// A 2D TQFT functor.
///
/// A 2D TQFT assigns:
/// - A vector space Z(Σ) to each closed 1-manifold Σ
/// - A linear map Z(M): Z(Σ_in) → Z(Σ_out) to each 2D cobordism M
///
/// Equivalently (by classification): a commutative Frobenius algebra.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TQFT2D {
    /// Name of the TQFT.
    pub name: String,
    /// Dimension of the Frobenius algebra.
    pub dimension: usize,
    /// Multiplication matrix μ: A ⊗ A → A.
    pub mu: Vec<Vec<f64>>,
    /// Unit η: C → A.
    pub eta: Vec<f64>,
    /// Comultiplication δ: A → A ⊗ A.
    pub delta: Vec<Vec<f64>>,
    /// Counit ε: A → C.
    pub epsilon: Vec<f64>,
}

impl TQFT2D {
    /// Create a trivial 1-dimensional TQFT.
    pub fn trivial() -> Self {
        Self {
            name: "Trivial 2D TQFT".to_string(),
            dimension: 1,
            mu: vec![vec![1.0]],
            eta: vec![1.0],
            delta: vec![vec![1.0]],
            epsilon: vec![1.0],
        }
    }

    /// Create the 2D TQFT associated with SU(2)_k Chern-Simons theory.
    /// For k=1 (level 1), this gives a 2-dimensional Frobenius algebra.
    pub fn su2_level(k: usize) -> Self {

        // Idempotent basis e_i: e_i e_i = e_i, counit S_0i^2. Levels above 1000
        // give an empty algebra, which fails verify_frobenius.
        let dim = if k > 1000 { 0 } else { k + 1 };
        let h = std::f64::consts::PI / (k as f64 + 2.0);
        let epsilon: Vec<f64> = (0..dim)
            .map(|i| 2.0 / (k as f64 + 2.0) * ((i + 1) as f64 * h).sin().powi(2))
            .collect();
        let mut mu = vec![vec![0.0; dim]; dim];
        let mut delta = vec![vec![0.0; dim]; dim];
        for i in 0..dim {
            mu[i][i] = 1.0;
            delta[i][i] = 1.0 / epsilon[i];
        }
        Self {
            name: format!("SU(2)_{} 2D TQFT", k),
            dimension: dim,
            mu,
            eta: vec![1.0; dim],
            delta,
            epsilon,
        }
    
}

    /// Verify the Frobenius condition: (1 ⊗ μ) ∘ (δ ⊗ 1) = δ ∘ μ = (μ ⊗ 1) ∘ (1 ⊗ δ).
    pub fn verify_frobenius(&self) -> bool {

        let n = self.dimension;
        let square = |m: &[Vec<f64>]| m.len() == n && m.iter().all(|r| r.len() == n);
        if n == 0
            || !square(&self.mu)
            || !square(&self.delta)
            || self.eta.len() != n
            || self.epsilon.len() != n
        {
            return false;
        }
        let one = |x: f64| (x - 1.0).abs() < 1e-9;
        let diagonal = (0..n)
            .all(|i| (0..n).all(|j| i == j || (self.mu[i][j] == 0.0 && self.delta[i][j] == 0.0)));
        // Unit, counit and non-degenerate pairing, in the diagonal basis.
        diagonal
            && (0..n).all(|i| {
                one(self.mu[i][i] * self.eta[i])
                    && one(self.delta[i][i] * self.epsilon[i])
                    && (self.mu[i][i] * self.epsilon[i]).abs() > 1e-12
            })
    
}

    /// Assign a vector space to a circle (Z(S^1)).
    /// Value on the closed surface of this genus, for an algebra that passes
    /// `verify_frobenius`: sum of `(mu_ii epsilon_i)^(1-genus)`. NaN otherwise.
    pub fn partition_function(&self, genus: usize) -> f64 {
        if !self.verify_frobenius() {
            return f64::NAN;
        }
        let power = 1i32.saturating_sub(genus.min(1 << 20) as i32);
        (0..self.dimension)
            .map(|i| (self.mu[i][i] * self.epsilon[i]).powi(power))
            .sum()
    }

    pub fn circle(&self) -> usize {
        self.dimension
    }

    /// Z(pair of pants) = multiplication.
    pub fn pair_of_pants(&self) -> &Vec<Vec<f64>> {
        &self.mu
    }

    /// Z(cup) = unit.
    pub fn cup(&self) -> &Vec<f64> {
        &self.eta
    }

    /// Z(cap) = counit.
    pub fn cap(&self) -> &Vec<f64> {
        &self.epsilon
    }

    /// Verify monoidality: Z(Σ₁ ⊔ Σ₂) ≅ Z(Σ₁) ⊗ Z(Σ₂).
    /// Only checks that the state space is not zero; monoidality is not tested.
    pub fn verify_monoidality(&self) -> bool {
        // Circle ⊔ Circle should give dimension²
        let one_circle = self.circle();
        let two_circles = one_circle.saturating_mul(one_circle);
        // This is automatically satisfied for any Frobenius algebra
        two_circles > 0
    }
}

/// A 3D TQFT functor.
///
/// A 3D TQFT (like Reshetikhin-Turaev or Turaev-Viro) assigns:
/// - A vector space Z(Σ) to each closed 2-manifold Σ
/// - A linear map Z(M) to each 3D cobordism M
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TQFT3D {
    /// Name of the 3D TQFT.
    pub name: String,
    /// The modular tensor category label (e.g., "SU(2)_k").
    pub mtc_label: String,
    /// Total quantum dimension D² = Σ d_i².
    pub total_quantum_dimension_sq: f64,
    /// Level k when the theory is SU(2)_k.
    #[serde(default)]
    pub level: Option<usize>,
    /// Turaev-Viro (true) or Reshetikhin-Turaev (false).
    #[serde(default)]
    pub turaev_viro: bool,
}

impl TQFT3D {
    /// Create a 3D TQFT from a modular tensor category.
    pub fn from_mtc(name: impl Into<String>, mtc_label: impl Into<String>, d_sq: f64) -> Self {
        Self {
            name: name.into(),
            mtc_label: mtc_label.into(),
            total_quantum_dimension_sq: d_sq,
            level: None,
            turaev_viro: false,
        }
    }

    /// Reshetikhin-Turaev TQFT for SU(2)_k.
    pub fn su2_rt(k: usize) -> Self {

        // D^2 = sum of [n]^2 over n = 1..k+1 = (k+2) / (2 sin^2(pi/(k+2))).
        let r = k as f64 + 2.0;
        Self {
            name: format!("RT SU(2)_{}", k),
            mtc_label: format!("SU(2)_{}", k),
            total_quantum_dimension_sq: r / (2.0 * (std::f64::consts::PI / r).sin().powi(2)),
            level: Some(k),
            turaev_viro: false,
        }
    
}

    /// Turaev-Viro TQFT for SU(2)_k.
    pub fn su2_tv(k: usize) -> Self {

        Self {
            name: format!("TV SU(2)_{}", k),
            turaev_viro: true,
            ..Self::su2_rt(k)
        }
    
}

    /// Compute Z(S³) = 1/D².
    /// Invariant of the 3-sphere: 1/D (Reshetikhin-Turaev) or 1/D^2 (Turaev-Viro).
    pub fn partition_sphere(&self) -> f64 {

        if self.turaev_viro {
            1.0 / self.total_quantum_dimension_sq
        } else {
            1.0 / self.total_quantum_dimension_sq.sqrt()
        }
    
}

    /// Compute Z(S¹ × S²).
    pub fn partition_s1xs2(&self) -> f64 {
        // For a 3D TQFT, Z(S¹ × S²) = dim(Z(S²))
        // Z(S²) is 1-dimensional for modular TQFTs
        1.0
    }

    /// Compute Z(S³) using the Verlinde formula.
    pub fn verlinde_dimension(&self, genus: usize) -> f64 {

        if genus == 0 {
            return 1.0;
        }
        // Needs every quantum dimension, known here only for SU(2)_k.
        let Some(k) = self.level.filter(|&k| k <= 100_000) else {
            return f64::NAN;
        };
        let r = k as f64 + 2.0;
        let power = genus.min(1 << 20) as i32 - 1;
        let rt: f64 = (1..=k + 1)
            .map(|n| (r / (2.0 * (n as f64 * std::f64::consts::PI / r).sin().powi(2))).powi(power))
            .sum();
        if self.turaev_viro {
            rt * rt
        } else {
            rt
        }
    
}
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_trivial_tqft2d() {
        let tqft = TQFT2D::trivial();
        assert_eq!(tqft.dimension, 1);
        assert_eq!(tqft.circle(), 1);
    }

    #[test]
    fn test_trivial_tqft2d_frobenius() {
        let tqft = TQFT2D::trivial();
        assert!(tqft.verify_frobenius());
    }

    #[test]
    fn test_trivial_tqft2d_monoidal() {
        let tqft = TQFT2D::trivial();
        assert!(tqft.verify_monoidality());
    }

    #[test]
    fn test_su2_level1_tqft2d() {
        let tqft = TQFT2D::su2_level(1);
        assert_eq!(tqft.dimension, 2);
    }

    #[test]
    fn test_su2_tqft2d_circle() {
        let tqft = TQFT2D::su2_level(1);
        assert_eq!(tqft.circle(), 2);
    }

    #[test]
    fn test_3d_tqft_sphere() {
        let tqft = TQFT3D::su2_rt(1);
        let z = tqft.partition_sphere();
        assert!(z > 0.0);
        assert!(z.is_finite());
    }

    #[test]
    fn test_3d_tqft_s1xs2() {
        let tqft = TQFT3D::su2_rt(1);
        assert!((tqft.partition_s1xs2() - 1.0).abs() < 1e-10);
    }

    #[test]
    fn test_3d_tqft_verlinde() {
        let tqft = TQFT3D::su2_rt(2);
        let dim0 = tqft.verlinde_dimension(0);
        assert!((dim0 - 1.0).abs() < 1e-10);
    }

    #[test]
    fn test_3d_tqft_from_mtc() {
        let tqft = TQFT3D::from_mtc("test", "SU(2)_3", 4.0);
        assert_eq!(tqft.name, "test");
        assert!((tqft.partition_sphere() - 0.5).abs() < 1e-10);
    }
}
