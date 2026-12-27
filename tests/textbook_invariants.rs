use lau_quantum_topology::anyon::fuse_fibonacci;
use lau_quantum_topology::*;
use nalgebra::Complex;

#[test]
fn test_fibonacci_fusion_tau_tau() {
    let result = fuse_fibonacci(&AnyonType::Fibonacci, &AnyonType::Fibonacci);
    assert_eq!(result.outcomes.len(), 2);
    assert!(result.outcomes.contains(&AnyonType::Vacuum));
    assert!(result.outcomes.contains(&AnyonType::Fibonacci));
}

#[test]
fn test_fibonacci_fusion_with_vacuum() {
    let result = fuse_fibonacci(&AnyonType::Vacuum, &AnyonType::Fibonacci);
    assert_eq!(result.outcomes, vec![AnyonType::Fibonacci]);

    let result2 = fuse_fibonacci(&AnyonType::Fibonacci, &AnyonType::Vacuum);
    assert_eq!(result2.outcomes, vec![AnyonType::Fibonacci]);
}

#[test]
fn test_vacuum_fusion() {
    let result = fuse_fibonacci(&AnyonType::Vacuum, &AnyonType::Vacuum);
    assert_eq!(result.outcomes, vec![AnyonType::Vacuum]);
}

#[test]
fn test_jones_polynomial_trefoil_at_2() {
    let mut word = BraidWord::identity(2);
    word.sigma(0).sigma(0).sigma(0);
    let braid = Braid::new(word);
    let jones = jones_polynomial(&braid, Complex::new(2.0, 0.0));
    assert!((jones.re + 6.0).abs() < 1e-9);
}

#[test]
fn test_modular_tensor_category_fibonacci_verlinde() {
    let mtc = ModularTensorCategory::fibonacci();
    assert!(mtc.verify_verlinde());
}

#[test]
fn test_modular_tensor_category_fibonacci_modular_relation() {
    let mtc = ModularTensorCategory::fibonacci();
    assert!(mtc.verify_modular_relation());
}

#[test]
fn test_braid_identity_trivial() {
    let mut bw = BraidWord::identity(3);
    bw.sigma(0).sigma_inv(0);
    assert!(bw.is_identity_trivial());
}

#[test]
fn test_braid_yang_baxter_relation() {
    let t = Complex::new(0.5, 0.3);
    assert!(Braid::verify_yang_baxter(4, 0, t));
}

#[test]
fn test_braid_far_commutativity() {
    let t = Complex::new(0.7, 0.2);
    assert!(Braid::verify_far_commutativity(5, 0, 2, t));
}

#[test]
fn test_topological_gate_hadamard_unitary() {
    let h = TopologicalGate::hadamard();
    assert!(h.is_unitary());
}
