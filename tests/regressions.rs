use lau_quantum_topology::anyon::*;
use lau_quantum_topology::braid::{Braid, BraidWord};
use lau_quantum_topology::*;
use nalgebra::Complex;

type C = Complex<f64>;
fn close(a: C, b: C) {
    assert!((a - b).norm() < 1e-9 * (1.0 + b.norm()), "{a} vs {b}");
}

/// Letters are +-(index + 1).
fn word(n: usize, letters: &[i32]) -> BraidWord {
    let mut w = BraidWord::identity(n);
    for &x in letters {
        let i = x.unsigned_abs() as usize - 1;
        if x > 0 {
            w.sigma(i);
        } else {
            w.sigma_inv(i);
        }
    }
    w
}
fn v(n: usize, letters: &[i32], t: f64) -> C {
    jones_polynomial(&Braid::new(word(n, letters)), C::new(t, 0.0))
}

struct Lcg(u64);
impl Lcg {
    fn below(&mut self, n: u64) -> u64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1);
        (self.0 >> 33) % n
    }
    fn word(&mut self, n: usize, len: u64) -> Vec<i32> {
        (0..len)
            .map(|_| {
                let x = self.below(n as u64 - 1) as i32 + 1;
                if self.below(2) == 0 {
                    x
                } else {
                    -x
                }
            })
            .collect()
    }
}

#[test]
fn jones_of_tabulated_knots() {
    for t in [2.0_f64, 0.7, 3.5] {
        let r = |x: f64| C::new(x, 0.0);
        close(v(2, &[1], t), r(1.0));
        close(v(2, &[1, 1, 1], t), r(t + t.powi(3) - t.powi(4)));
        close(v(2, &[-1, -1, -1], t), r(1.0 / t + t.powi(-3) - t.powi(-4)));
        close(v(2, &[1, 1], t), r(-t.sqrt() - t.powf(2.5)));
        close(
            v(3, &[1, -2, 1, -2], t),
            r(t * t - t + 1.0 - 1.0 / t + t.powi(-2)),
        );
        close(v(2, &[], t), r(-t.sqrt() - 1.0 / t.sqrt()));
    }
}

#[test]
fn jones_is_invariant_under_markov_moves() {
    let mut r = Lcg(11);
    for _ in 0..40 {
        let w = r.word(3, 6);
        let base = v(3, &w, 1.7);
        let g = r.word(3, 1)[0];
        let mut conjugated = vec![g];
        conjugated.extend(&w);
        conjugated.push(-g);
        close(v(3, &conjugated, 1.7), base);
        for s in [3, -3] {
            let mut stabilised = w.clone();
            stabilised.push(s);
            close(v(4, &stabilised, 1.7), base);
        }
    }
}

#[test]
fn trivial_braid_is_decided_by_the_group_not_the_permutation() {
    assert!(!word(3, &[1, 1, -2, -2]).is_identity_trivial());
    assert!(word(3, &[1, 2, 1, -2, -1, -2]).is_identity_trivial());
    assert!(word(4, &[1, 3, -1, -3]).is_identity_trivial());
    let mut r = Lcg(5);
    for _ in 0..30 {
        let w = r.word(4, 5);
        let mut both = w.clone();
        both.extend(w.iter().rev().map(|x| -x));
        assert!(word(4, &both).is_identity_trivial());
    }
}

#[test]
fn reduced_burau_is_a_representation_with_the_alexander_determinant() {
    let t = C::new(0.3, 0.8);
    let m = |n: usize, w: &[i32]| Braid::new(word(n, w)).reduced_burau_matrix(t);
    for n in 3..6 {
        for i in 1..n as i32 - 1 {
            let d = m(n, &[i, i + 1, i]) - m(n, &[i + 1, i, i + 1]);
            assert!(d.norm() < 1e-9, "n={n} i={i}");
            assert!((m(n, &[i, -i]) - m(n, &[])).norm() < 1e-9);
        }
    }
    // Trefoil: det(I - B) = (t^2 - t + 1)/t * t (1 + t), up to a unit.
    let d = (m(2, &[]) - m(2, &[1, 1, 1])).determinant();
    close(d, C::new(1.0, 0.0) + t * t * t);
}

#[test]
fn ising_sigma_squared_contains_the_fermion() {
    let out = fuse_ising(&AnyonType::Ising, &AnyonType::Ising).outcomes;
    assert_eq!(out, vec![AnyonType::Vacuum, AnyonType::Psi]);
    // Ribbon relation: (R^{aa}_c)^2 = theta_c / theta_a^2.
    for (a, (r1, r2), c2) in [
        (AnyonType::Ising, ising_r_matrix(), AnyonType::Psi),
        (
            AnyonType::Fibonacci,
            fibonacci_r_matrix(),
            AnyonType::Fibonacci,
        ),
    ] {
        let inv = (a.topological_spin() * a.topological_spin()).inv();
        close(r1 * r1, inv);
        close(r2 * r2, inv * c2.topological_spin());
    }
}

#[test]
fn su2_dimensions() {
    let expected = [(1, 2.0, 2.0), (2, 4.0, 3.0)];
    for (k, d_sq, torus) in expected {
        let z = TQFT3D::su2_rt(k);
        assert!((z.total_quantum_dimension_sq - d_sq).abs() < 1e-12);
        assert!((z.partition_sphere() - 1.0 / d_sq.sqrt()).abs() < 1e-12);
        assert!((z.verlinde_dimension(1) - torus).abs() < 1e-9);
        let a = TQFT2D::su2_level(k);
        assert!(a.verify_frobenius());
        for g in 0..4 {
            assert!((a.partition_function(g) - z.verlinde_dimension(g)).abs() < 1e-8);
        }
    }
    assert!((TQFT3D::su2_rt(1).verlinde_dimension(3) - 8.0).abs() < 1e-9);
}

#[test]
fn modular_relation_and_odd_input() {
    for mut m in [
        ModularTensorCategory::fibonacci(),
        ModularTensorCategory::ising(),
    ] {
        assert!(m.verify_modular_relation());
        m.t_matrix[1][1] = -m.t_matrix[1][1];
        assert!(!m.verify_modular_relation());
        m.s_matrix[0].pop();
        assert!(!m.verify_s_unitarity() && !m.verify_verlinde());
    }
    let bad = Braid::new(word(1, &[1]));
    assert!(jones_polynomial(&bad, C::new(2.0, 0.0)).re.is_nan());
    assert!(!bad.word.is_identity_trivial());
    assert!(v(2, &[1; 40], 2.0).re.is_nan());
    assert!(TopologicalGate::cnot()
        .apply(&[C::new(1.0, 0.0)])
        .is_empty());
}

#[test]
fn a_word_times_its_inverse_is_trivial_when_long() {
    let mut w = lau_quantum_topology::BraidWord::identity(3);
    for _ in 0..30 {
        w.sigma(0).sigma_inv(1);
    }
    assert!(w.compose(&w.inverse()).is_identity_trivial());
    assert!(!w.compose(&w).is_identity_trivial());
}
