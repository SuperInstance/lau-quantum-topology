//! Proving-ground harness for `lau-quantum-topology`: runs the README quick-start workload
//! 20 times, asserting its checks every iteration, and prints a deterministic
//! iteration count plus measured wall time. Same count on every machine;
//! elapsed time is the measured part. See docs/THOR-PROVING-GROUND.md.
#![allow(unused_variables, unused_mut)]

use lau_quantum_topology::anyon::fuse_fibonacci;
use lau_quantum_topology::{jones_polynomial, AnyonType, Braid, BraidWord, ModularTensorCategory};
use nalgebra::Complex;

fn main() {
    let iterations: u64 = 20;
    let start = std::time::Instant::now();
    let mut count_checksum: u64 = 0;
    for i in 0..iterations {
        count_checksum += i + 1;
        // Fibonacci anyon fusion: τ ⊗ τ = 1 ⊕ τ
        let tau = AnyonType::Fibonacci;
        assert_eq!(fuse_fibonacci(&tau, &tau).outcomes.len(), 2);

        // σ₁³ in B₂ (generators are numbered from 0 in the code); its closure is a trefoil.
        let mut word = BraidWord::identity(2);
        word.sigma(0).sigma(0).sigma(0);
        let braid = Braid::new(word);

        // V(t) = t + t³ - t⁴, so V(2) = -6
        let jones = jones_polynomial(&braid, Complex::new(2.0, 0.0));
        assert!((jones.re + 6.0).abs() < 1e-9);

        let mtc = ModularTensorCategory::fibonacci();
        assert!(mtc.verify_verlinde()); // Verlinde formula
        assert!(mtc.verify_modular_relation()); // (ST)³ = (p₊/D) S²
    }
    let elapsed_ms = start.elapsed().as_secs_f64() * 1000.0;
    println!(
        "proving_ground crate=lau-quantum-topology iterations={iterations} count_checksum={count_checksum} elapsed_ms={elapsed_ms:.3}"
    );
}
