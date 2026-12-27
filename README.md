# lau-quantum-topology

Small, exact-case calculations only: two anyon theories (Fibonacci and Ising), Jones polynomials of braid closures with at most 20 crossings, SU(2)_k dimensions, and textbook gate matrices. It does not compile gates into braids or simulate a quantum computer. Numbers are dimensionless f64.

Anyons are particles in 2D whose exchange isn't just a sign flip — it's a phase, and that phase depends on the *path* taken. Braid them, measure the result, and you've performed a computation that's topologically protected. Even a hermit crab scrambling the path can't change the outcome.

This crate implements the mathematics: braid groups, anyon fusion rules, quantum gate matrices, Jones polynomials, TQFT, and modular tensor categories.

## The math in 60 seconds

The **braid group** Bₙ has generators σ₁...σₙ₋₁ (swapping adjacent strands) with relations σᵢσⱼ = σⱼσᵢ for |i-j|>1 and σᵢσᵢ₊₁σᵢ = σᵢ₊₁σᵢσᵢ₊₁. These aren't just abstract — they model anyon braiding in 2D topological phases.

Key structures:

- **Fibonacci anyons:** τ × τ = 1 + τ, the simplest universal anyon for TQC
- **Ising anyons:** σ × σ = 1 + ψ, relevant to Majorana zero modes
- **Jones polynomial:** V_L(t) computed by the Kauffman bracket state sum on the braid closure, `V(t) = (-A³)^(-writhe) <D>` with `A = t^(-1/4)`
- **TQFT:** a functor from the cobordism category to Vect, assigning vector spaces to surfaces
- **Modular tensor categories:** S-matrix, T-matrix, fusion rules, Verlinde formula

References: Wang, *Topological Quantum Computation* (2010); Kitaev, *Fault-tolerant quantum computation by anyons* (2003)

## Install

```toml
[dependencies]
lau-quantum-topology = { git = "https://github.com/SuperInstance/lau-quantum-topology" }
nalgebra = "0.33"
```

Released versions are listed on crates.io (see crates.io).

## Quick start

```rust
use lau_quantum_topology::anyon::fuse_fibonacci;
use lau_quantum_topology::{jones_polynomial, AnyonType, Braid, BraidWord, ModularTensorCategory};
use nalgebra::Complex;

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
```

## Key types

| Type | What it is |
|------|-----------|
| `AnyonType` | Vacuum, Fibonacci τ, Ising σ and ψ; fusion, R and F matrices are functions in `anyon` |
| `BraidWord`, `Braid` | Words in Bₙ, Burau matrices, exact trivial-braid test (false if the words grow too long) |
| `TopologicalGate` | Hand-written H, CNOT, X, S, T matrices |
| `jones_polynomial` | V(t) of a braid closure |
| `TQFT2D`, `TQFT3D` | A diagonal Frobenius algebra; SU(2)_k invariants of the sphere and closed surfaces |
| `ModularTensorCategory` | S and T matrices, fusion rules, quantum dimensions |

## Version history

See [CHANGELOG.md](CHANGELOG.md) and crates.io.

## Limitations

This is a 0.x research-grade crate: the API may change between minor versions, and it has not been independently audited. Where results are numerical, they are computed in floating point with tolerances, so validate against your own references before relying on them in production.

## Links

- API docs: https://docs.rs/lau-quantum-topology
- crates.io: https://crates.io/crates/lau-quantum-topology
- Sibling crate: [lau-hodge-theory](https://crates.io/crates/lau-hodge-theory)
- Sibling crate: [lau-algebraic-geometry](https://crates.io/crates/lau-algebraic-geometry)
- Sibling crate: [lau-category-theory](https://crates.io/crates/lau-category-theory)
- Sibling crate: [lau-dg-algebra](https://crates.io/crates/lau-dg-algebra)

## License

MIT

## Contributing

[Open an issue](https://github.com/SuperInstance/lau-quantum-topology/issues) or PR. We'd love:

- More anyon models (SU(2)ₖ for k>2)
- Efficient braid simplification algorithms
- Connections to condensed matter simulation
