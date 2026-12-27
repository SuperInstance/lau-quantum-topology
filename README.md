# lau-quantum-topology

Exact-case calculations for topological quantum computing: anyon theories, braids, Jones polynomials, TQFT, and modular tensor categories.

## Why it exists

This crate computes topological invariants and structures from quantum topology, specifically for anyon braiding and TQFTs. It does NOT simulate quantum circuits or compile gates into braids. It does NOT implement general-purpose braid simplification or quantum error correction.

It is NOT a replacement for `qiskit` or `pytket` for quantum computing, nor for `knottheory` or `SnapPy` for knot theory. It is NOT a general-purpose TQFT engine or quantum field theory simulator.

Prior-art check (2026-12-27, crates.io API): no crate by that name was found on crates.io in the 2026-12-27 check, and no direct equivalent is claimed under the names `knot-invariants` or `topological-quantum-computing`; no direct equivalent is claimed.

## Theory

**Anyon fusion rules** define how anyons combine: τ × τ = 1 + τ (Fibonacci), σ × σ = 1 + ψ (Ising). Fusion outcomes are ordered by type.

**Jones polynomial** V_L(t) is computed by the Kauffman bracket state sum on the braid closure: V(t) = (-A³)^(-writhe) <D> with A = t^(-1/4). The writhe is the sum of exponents of generators.

**Modular tensor categories** (MTCs) are symmetric monoidal categories with simple objects, fusion rules, S-matrix, T-matrix, and quantum dimensions. The S-matrix satisfies unitarity, and the modular relation (ST)³ = (p₊/D) S² holds.

**Braid group** Bₙ has generators σ₁...σₙ₋₁ with σᵢσⱼ = σⱼσᵢ for |i-j|>1 and σᵢσᵢ₊₁σᵢ = σᵢ₊₁σᵢσᵢ₊₁. The Burau representation is computed via unreduced and reduced matrices.

**Topological quantum gates** are unitary matrices approximated via braiding. The gate set includes Hadamard, CNOT, Pauli-X, S, and T.

**TQFT axioms** define functors from cobordism categories to vector spaces. A 2D TQFT is a Frobenius algebra, and a 3D TQFT assigns invariants to closed manifolds.

## Worked examples

The Jones polynomial of the trefoil knot closure σ₀³ in B₂ is V(t) = t + t³ - t⁴. At t = 2, this evaluates to -6.

```rust
use lau_quantum_topology::{jones_polynomial, Braid, BraidWord};
use nalgebra::Complex;

let mut word = BraidWord::identity(2);
word.sigma(0).sigma(0).sigma(0);
let braid = Braid::new(word);
let jones = jones_polynomial(&braid, Complex::new(2.0, 0.0));
assert!((jones.re + 6.0).abs() < 1e-9);
```

The Fibonacci modular tensor category verifies the Verlinde formula and modular relation.

```rust
use lau_quantum_topology::ModularTensorCategory;

let mtc = ModularTensorCategory::fibonacci();
assert!(mtc.verify_verlinde());
assert!(mtc.verify_modular_relation());
```

## API guide

```toml
lau-quantum-topology = "0.2"
```

**Public signatures:**

- `fuse_fibonacci(a: &AnyonType, b: &AnyonType) -> FusionResult`
- `jones_polynomial(braid: &Braid, t: Complex<f64>) -> Complex<f64>`
- `ModularTensorCategory::fibonacci() -> ModularTensorCategory`
- `Braid::new(word: BraidWord) -> Braid`
- `TopologicalGate::hadamard() -> TopologicalGate`

**Cost:** O(n²) for matrix operations, O(2^c) for Jones polynomial state sum where c is crossings.

**Failure modes:** Panics on invalid braid words, returns NaN for invalid inputs, returns 0×0 matrices for invalid operations.

## Honest limitations

- Only supports Fibonacci and Ising anyon theories.
- Jones polynomial computation is exponential in crossings.
- Braid identity testing is limited to 100,000 letters.
- No support for SU(2)_k for k > 2.
- No quantum circuit simulation or compilation.

## Interconnections

This crate connects to `lau-hodge-theory` via Frobenius algebras, to `lau-category-theory` via modular tensor categories, and to `lau-dg-algebra` via TQFT structures.

## References

- Wang, *Topological Quantum Computation* (2010)
- Kitaev, *Fault-tolerant quantum computation by anyons* (2003)

## Not this? Look next

- `knot-invariants` (2026-12-27): More general knot invariants, less precise anyon data.
- `topological-quantum-computing` (2026-12-27): More general braids, less precise MTCs.

## Goes with

- `lau-hodge-theory` (Frobenius algebras)
- `lau-category-theory` (modular tensor categories)
- `lau-dg-algebra` (TQFT structures)

## Help improve / expand

- File an issue for missing anyon models (e.g., SU(2)_k for k > 2)
- Add invariant test for `jones_polynomial` with known knots
- Implement efficient braid simplification algorithm
- Add connections to condensed matter simulation libraries
