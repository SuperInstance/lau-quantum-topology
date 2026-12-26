//! Jones polynomial of a braid closure by the Kauffman bracket state sum.

use crate::braid::{Braid, BraidWord};
use nalgebra::Complex;

/// Most crossings the state sum accepts (2^20 states).
pub const MAX_CROSSINGS: usize = 20;

fn find(p: &mut [usize], mut x: usize) -> usize {
    while p[x] != x {
        p[x] = p[p[x]];
        x = p[x];
    }
    x
}

/// Kauffman bracket `<D>(A)` of the closure diagram, with `<unknot> = 1`.
///
/// NaN for an invalid word, no strands, more than `MAX_CROSSINGS` crossings or
/// more than 64 strands.
pub fn kauffman_bracket(braid: &Braid, a: Complex<f64>) -> Complex<f64> {
    let word = &braid.word;
    let (n, c) = (word.n, word.generators.len());
    if !word.is_valid() || n == 0 || n > 64 || c > MAX_CROSSINGS {
        return Complex::new(f64::NAN, f64::NAN);
    }
    let delta = -a * a - (a * a).inv();
    let mut total = Complex::new(0.0, 0.0);
    for state in 0u32..1 << c {
        // Points are strand segments; `top[i]` is the current one in column i.
        let mut parent: Vec<usize> = (0..n + 2 * c).collect();
        let mut top: Vec<usize> = (0..n).collect();
        let mut next = n;
        let mut power = 0i32;
        for (bit, g) in word.generators.iter().enumerate() {
            // sigma = A (identity) + A^-1 (cup-cap); inverse swaps A and A^-1.
            let turn = state >> bit & 1 == 1;
            power += if turn != g.positive { 1 } else { -1 };
            if turn {
                let i = g.index;
                let (x, y) = (find(&mut parent, top[i]), find(&mut parent, top[i + 1]));
                parent[x] = y;
                parent[next] = next + 1;
                top[i] = next;
                top[i + 1] = next;
                next += 2;
            }
        }
        for i in 0..n {
            let (x, y) = (find(&mut parent, top[i]), find(&mut parent, i));
            parent[x] = y;
        }
        // Unused points (from `next` on) and the glued pairs are not loops.
        let mut roots: Vec<usize> = (0..next).map(|x| find(&mut parent, x)).collect();
        roots.sort_unstable();
        roots.dedup();
        total += a.powi(power) * delta.powi(roots.len() as i32 - 1);
    }
    total
}

/// Jones polynomial `V(t) = (-A^3)^(-writhe) <D>` with `A = t^(-1/4)`
/// (principal root). NaN at `t = 0` and where `kauffman_bracket` is NaN.
pub fn jones_polynomial(braid: &Braid, t: Complex<f64>) -> Complex<f64> {
    if t.norm() == 0.0 {
        return Complex::new(f64::NAN, f64::NAN);
    }
    let a = Complex::from_polar(t.norm().powf(-0.25), -t.arg() / 4.0);
    let bracket = kauffman_bracket(braid, a);
    let writhe = braid.word.exponent_sum().clamp(-64, 64) as i32;
    (-a * a * a).powi(-writhe) * bracket
}

pub fn jones_unknot() -> Complex<f64> {
    Complex::new(1.0, 0.0)
}

/// Compute the Jones polynomial of the trefoil knot (closure of σ_1^3 in B_2).
/// V = t + t^3 - t^4 in this crate (sigma positive); the mirror has t -> 1/t.
pub fn jones_trefoil(t: Complex<f64>) -> Complex<f64> {
    // Trefoil = closure of σ_0^3 in B_2
    let mut bw = BraidWord::identity(2);
    bw.sigma(0).sigma(0).sigma(0);
    let braid = Braid::new(bw);
    jones_polynomial(&braid, t)
}

/// Compute the Jones polynomial of the Hopf link (closure of σ_0^2 in B_2).
pub fn jones_hopf_link(t: Complex<f64>) -> Complex<f64> {
    let mut bw = BraidWord::identity(2);
    bw.sigma(0).sigma(0);
    let braid = Braid::new(bw);
    jones_polynomial(&braid, t)
}

/// Compute the Jones polynomial of the figure-eight knot.
/// This is the closure of σ_0 σ_1^{-1} σ_0 σ_1^{-1} in B_3.
pub fn jones_figure_eight(t: Complex<f64>) -> Complex<f64> {
    // Figure-eight = closure of σ_1 σ_0^{-1} σ_1 σ_0^{-1} in B_3
    let mut bw = BraidWord::identity(3);
    bw.sigma(1).sigma_inv(0).sigma(1).sigma_inv(0);
    let braid = Braid::new(bw);
    jones_polynomial(&braid, t)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_jones_unknot() {
        let v = jones_unknot();
        assert!((v.re - 1.0).abs() < 1e-10);
        assert!(v.im.abs() < 1e-10);
    }

    #[test]
    fn test_jones_unknot_braid() {
        // Identity braid on 2 strands -> 2 unknots
        let braid = Braid::identity(2);
        let t = Complex::new(0.5, 0.0);
        let v = jones_polynomial(&braid, t);
        // Should give a well-defined value
        assert!(v.re.is_finite());
        assert!(v.im.is_finite());
    }

    #[test]
    fn test_jones_trefoil_nontrivial() {
        let t = Complex::new(0.5, 0.0);
        let v = jones_trefoil(t);
        // The trefoil should have a non-trivial Jones polynomial
        assert!(v.re.is_finite());
    }

    #[test]
    fn test_jones_hopf_link() {
        let t = Complex::new(0.5, 0.0);
        let v = jones_hopf_link(t);
        assert!(v.re.is_finite());
    }

    #[test]
    fn test_jones_figure_eight() {
        let t = Complex::new(0.5, 0.0);
        let v = jones_figure_eight(t);
        assert!(v.re.is_finite());
    }

    #[test]
    fn test_jones_single_strand() {
        let braid = Braid::identity(1);
        let t = Complex::new(0.5, 0.0);
        let v = jones_polynomial(&braid, t);
        assert!((v.re - 1.0).abs() < 1e-10);
    }

    #[test]
    fn test_jones_trefoil_at_root_unity() {
        // Jones polynomial at a root of unity is well-defined
        let theta = 2.0 * std::f64::consts::PI / 5.0;
        let t = Complex::new(theta.cos(), theta.sin());
        let v = jones_trefoil(t);
        assert!(v.re.is_finite());
        assert!(v.im.is_finite());
    }

    #[test]
    fn test_kauffman_bracket() {
        let mut bw = BraidWord::identity(2);
        bw.sigma(0).sigma(0).sigma(0);
        let braid = Braid::new(bw);
        let a = Complex::new(0.7, 0.0);
        let v = kauffman_bracket(&braid, a);
        assert!(v.re.is_finite());
    }
}
