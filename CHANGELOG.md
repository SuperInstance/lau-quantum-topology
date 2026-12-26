# Changelog

## 0.2.0

Breaking.

- `jones_polynomial` computes the Jones polynomial (it used a Burau
  determinant). `kauffman_bracket` returns the bracket.
- Ising `σ × σ = 1 + ψ`; new `AnyonType::Psi`.
- `is_identity_trivial` solves the word problem by handle reduction. It gives
  `false` above its work limit and above 256 strands.
- `reduced_burau_matrix` satisfies the braid relations; Burau products follow
  word order.
- SU(2)_k dimensions, sphere invariant and Verlinde dimensions corrected.
  `TQFT3D` has `level` and `turaev_viro`; `su2_level` is a Frobenius algebra.
- `linking_number` counts only crossings between components.
- `verify_modular_relation` checks the phase against the Gauss sum.
- Gates no longer claim a braid description.
- Invalid or oversized input gives NaN, empty or false instead of a panic.
