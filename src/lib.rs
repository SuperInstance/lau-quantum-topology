//!
//! # Example
//!
//! ```
//! //! Basic example for `lau-quantum-topology`, from the README quick-start (verified as a doctest where the crate includes it).
//! #![allow(unused_variables, unused_mut)]
//!
//! use lau_quantum_topology::anyon::fuse_fibonacci;
//! use lau_quantum_topology::{jones_polynomial, AnyonType, Braid, BraidWord, ModularTensorCategory};
//! use nalgebra::Complex;
//!
//! fn main() {
//!     // Fibonacci anyon fusion: τ ⊗ τ = 1 ⊕ τ
//!     let tau = AnyonType::Fibonacci;
//!     assert_eq!(fuse_fibonacci(&tau, &tau).outcomes.len(), 2);
//!
//!     // σ₁³ in B₂ (generators are numbered from 0 in the code); its closure is a trefoil.
//!     let mut word = BraidWord::identity(2);
//!     word.sigma(0).sigma(0).sigma(0);
//!     let braid = Braid::new(word);
//!
//!     // V(t) = t + t³ - t⁴, so V(2) = -6
//!     let jones = jones_polynomial(&braid, Complex::new(2.0, 0.0));
//!     assert!((jones.re + 6.0).abs() < 1e-9);
//!
//!     let mtc = ModularTensorCategory::fibonacci();
//!     assert!(mtc.verify_verlinde()); // Verlinde formula
//!     assert!(mtc.verify_modular_relation()); // (ST)³ = (p₊/D) S²
//!     println!("lau-quantum-topology basic example ok");
//! }
//! ```
//!
#![deny(unsafe_code)]
#![allow(clippy::needless_range_loop)]
//! # lau-quantum-topology
//!
//! Topological quantum computing primitives for agent reasoning.
//!
//! This crate implements:
//! - Anyon braiding (Fibonacci anyons, Ising anyons)
//! - Braid group representation (B_n generators and relations)
//! - Topological quantum gates from braids (CNOT, Hadamard via braiding)
//! - Jones polynomial computation from braids
//! - TQFT axioms (2D and 3D TQFT functors)
//! - Modular tensor categories (simple objects, fusion rules, S-matrix, T-matrix)
//! - Quantum dimension from fusion rules
//! - Application: agent reasoning as topological quantum computation

pub mod anyon;
pub mod braid;
pub mod gates;
pub mod jones;
pub mod mtc;
pub mod tqft;

pub use anyon::{Anyon, AnyonType, FusionResult};
pub use braid::{Braid, BraidWord};
pub use gates::TopologicalGate;
pub use jones::jones_polynomial;
pub use mtc::{FusionRule, ModularTensorCategory, SimpleObject};
pub use tqft::{TQFT2D, TQFT3D};

#[doc = include_str!("../README.md")]
#[cfg(doctest)]
pub struct ReadmeDoctests;
