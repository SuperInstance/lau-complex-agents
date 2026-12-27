//! Entire functions, Liouville theorem, order and type, Weierstrass factorization

use num_complex::Complex64;
use serde::{Deserialize, Serialize};

/// M(r), the largest |f| on the sampled circle. NaN if a value is NaN.
fn max_modulus(f: &dyn Fn(Complex64) -> Complex64, r: f64, n_theta: usize) -> f64 {
    let mut max = f64::NAN;
    for k in 0..n_theta.min(100_000) {
        let theta = 2.0 * std::f64::consts::PI * k as f64 / n_theta as f64;
        let v = f(Complex64::from_polar(r, theta)).norm();
        if v.is_nan() {
            return v;
        }
        max = max.max(v);
    }
    max
}

/// (r, M(r)) at the largest radius over 1 where M(r) is finite. `None` if there
/// is none or a sample is NaN.
fn outermost(
    f: &dyn Fn(Complex64) -> Complex64,
    radii: &[f64],
    n_theta: usize,
) -> Option<(f64, f64)> {
    let mut best: Option<(f64, f64)> = None;
    for &r in radii.iter().take(1000) {
        let m = max_modulus(f, r, n_theta);
        if m.is_nan() {
            return None;
        }
        if r > 1.0 && r.is_finite() && m.is_finite() && best.is_none_or(|b| r > b.0) {
            best = Some((r, m));
        }
    }
    best
}

/// Estimate of the order, log log M(r) / log r at the largest usable radius.
/// An estimate from one circle, not the limit. NaN if no radius is usable.
pub fn compute_order(f: &dyn Fn(Complex64) -> Complex64, radii: &[f64], n_theta: usize) -> f64 {
    match outermost(f, radii, n_theta) {
        Some((r, m)) if m > 1.0 => (m.ln().ln() / r.ln()).max(0.0),
        Some(_) => 0.0,
        None => f64::NAN,
    }
}

/// Whether the sampled values are all the same (to 1e-9), and the largest
/// modulus. `false` with no samples or a value that is not finite. Samples
/// cannot prove that a function is constant.
pub fn check_liouville(
    f: &dyn Fn(Complex64) -> Complex64,
    radii: &[f64],
    n_theta: usize,
) -> (bool, f64) {
    let pi = std::f64::consts::PI;
    let mut first = None;
    let mut same = true;
    let mut max_mod = 0.0_f64;
    let mut spread = 0.0_f64;
    for r in radii.iter().take(1000) {
        for k in 0..n_theta.min(100_000) {
            let theta = 2.0 * pi * k as f64 / n_theta as f64;
            let v = f(Complex64::from_polar(*r, theta));
            if !v.is_finite() {
                return (false, f64::NAN);
            }
            spread = spread.max((v - *first.get_or_insert(v)).norm());
            max_mod = max_mod.max(v.norm());
        }
    }
    same &= first.is_some() && spread <= 1e-9 * max_mod.max(1.0);
    (same, max_mod)
}

/// Estimate of the type, log M(r) / r^order at the largest usable radius. NaN
/// if `order` is not positive or no radius is usable.
pub fn compute_type(
    f: &dyn Fn(Complex64) -> Complex64,
    order: f64,
    radii: &[f64],
    n_theta: usize,
) -> f64 {
    match outermost(f, radii, n_theta) {
        Some((r, m)) if order > 0.0 => (m.ln() / r.powf(order)).max(0.0),
        _ => f64::NAN,
    }
}

/// Canonical Weierstrass factor.
/// E_p(z) = (1 - z) exp(z + z²/2 + ... + z^p/p)
pub fn weierstrass_factor(z: Complex64, p: usize) -> Complex64 {
    if p > 10_000 {
        return Complex64::new(f64::NAN, f64::NAN);
    }
    let one_minus_z = Complex64::new(1.0, 0.0) - z;
    let mut exponent = Complex64::new(0.0, 0.0);
    for k in 1..=p {
        exponent += z.powi(k as i32) / k as f64;
    }
    one_minus_z * exponent.exp()
}

/// Weierstrass product for a sequence of zeros.
/// f(z) = z^m * e^{g(z)} * Π E_p(z/a_n)
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct WeierstrassProduct {
    /// Multiplicity of zero at origin.
    pub origin_order: usize,
    /// Zeros (excluding origin).
    pub zeros: Vec<Complex64>,
    /// Genus of the canonical product.
    pub genus: usize,
    /// Entire function g(z) as coefficients of power series.
    pub g_coefficients: Vec<Complex64>,
}

impl WeierstrassProduct {
    pub fn new(origin_order: usize, zeros: Vec<Complex64>, genus: usize) -> Self {
        Self {
            origin_order,
            zeros,
            genus,
            g_coefficients: vec![Complex64::new(0.0, 0.0)],
        }
    }

    /// Evaluate the Weierstrass product at z.
    pub fn evaluate(&self, z: Complex64) -> Complex64 {
        // z^m
        let Ok(order) = i32::try_from(self.origin_order) else {
            return Complex64::new(f64::NAN, f64::NAN);
        };
        let mut result = z.powi(order);

        // Product of Weierstrass factors
        for a_n in &self.zeros {
            if *a_n == Complex64::new(0.0, 0.0) {
                result *= z; // a zero at the origin has no canonical factor
            } else {
                result *= weierstrass_factor(z / a_n, self.genus);
            }
        }

        // exp(g(z))
        let mut g_z = Complex64::new(0.0, 0.0);
        let mut z_power = Complex64::new(1.0, 0.0);
        for coeff in &self.g_coefficients {
            g_z += coeff * z_power;
            z_power *= z;
        }
        result * g_z.exp()
    }

    /// The smallest p with sum 1/|a|^(p+1) convergent over the non-zero zeros.
    /// Any finite list converges at p = 0, so this is always 0; the genus of an
    /// infinite sequence cannot be read from part of it.
    pub fn compute_genus(_zeros: &[Complex64]) -> usize {
        0
    }
}

/// Hadamard factorization: given the zeros, construct the Hadamard product.
pub fn hadamard_factorization(
    zeros: Vec<Complex64>,
    origin_order: usize,
    order: f64,
) -> WeierstrassProduct {
    let genus = order.floor() as usize;
    WeierstrassProduct::new(origin_order, zeros, genus)
}

/// All roots of a real polynomial, coefficients highest degree first, by
/// Durand-Kerner. Repeated roots come out less accurately. An error if the
/// polynomial is zero, has non-finite coefficients or degree over 200, or some
/// root is not found to a small backward error.
pub fn fundamental_theorem_of_algebra(coefficients: &[f64]) -> Result<Vec<Complex64>, String> {
    if coefficients.iter().any(|c| !c.is_finite()) {
        return Err("coefficients must be finite".into());
    }
    let Some(lead) = coefficients.iter().position(|&c| c != 0.0) else {
        return Err("every number is a root of the zero polynomial".into());
    };
    let monic: Vec<f64> = coefficients[lead..]
        .iter()
        .map(|c| c / coefficients[lead])
        .collect();
    let degree = monic.len() - 1;
    if degree > 200 || monic.iter().any(|c| !c.is_finite()) {
        return Err("degree over 200 or coefficients too far apart".into());
    }
    // Fujiwara's bound on the size of the roots.
    let radius = (1..=degree)
        .map(|k| monic[k].abs().powf(1.0 / k as f64))
        .fold(0.0_f64, f64::max)
        * 2.0;
    let radius = if radius > 0.0 { radius } else { 1.0 };
    let mut roots: Vec<Complex64> = (0..degree)
        .map(|k| {
            let theta = 2.0 * std::f64::consts::PI * k as f64 / degree as f64 + 0.4;
            Complex64::from_polar(radius, theta)
        })
        .collect();
    // Value of the polynomial and the size of its terms.
    let eval = |z: Complex64| {
        monic
            .iter()
            .fold((Complex64::new(0.0, 0.0), 0.0), |(p, s), &c| {
                (p * z + c, s * z.norm() + c.abs())
            })
    };
    for _ in 0..1000 {
        let mut moved = false;
        for i in 0..degree {
            let mut denom = Complex64::new(1.0, 0.0);
            for j in 0..degree {
                if j != i {
                    denom *= roots[i] - roots[j];
                }
            }
            let step = eval(roots[i]).0 / denom;
            if step.is_finite() {
                roots[i] -= step;
                moved |= step.norm() > 1e-15 * roots[i].norm().max(1.0);
            }
        }
        if !moved {
            break;
        }
    }
    let good = roots.iter().all(|&z| {
        let (p, size) = eval(z);
        p.norm() <= 1e-9 * size
    });
    if good {
        Ok(roots)
    } else {
        Err("Durand-Kerner did not converge".into())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn c(re: f64, im: f64) -> Complex64 {
        Complex64::new(re, im)
    }

    #[test]
    fn test_order_exp() {
        // e^z has order 1
        let f = |z: Complex64| z.exp();
        let radii: Vec<f64> = (1..10).map(|r| r as f64).collect();
        let order = compute_order(&f, &radii, 100);
        assert!((order - 1.0).abs() < 0.5);
    }

    #[test]
    fn test_order_exp_z_squared() {
        // e^{z^2} has order 2
        let f = |z: Complex64| (z * z).exp();
        let radii: Vec<f64> = (1..5).map(|r| r as f64).collect();
        let order = compute_order(&f, &radii, 100);
        assert!((order - 2.0).abs() < 1.0);
    }

    #[test]
    fn test_liouville_constant() {
        let f = |_z: Complex64| c(5.0, 3.0);
        let (is_const, _) = check_liouville(&f, &[1.0, 2.0, 5.0], 50);
        assert!(is_const);
    }

    #[test]
    fn test_liouville_not_constant() {
        let f = |z: Complex64| z;
        let (is_const, _) = check_liouville(&f, &[1.0, 5.0, 10.0], 50);
        assert!(!is_const);
    }

    #[test]
    fn test_weierstrass_factor_zero() {
        // E_p(0) = 1
        let result = weierstrass_factor(c(0.0, 0.0), 2);
        assert!((result - c(1.0, 0.0)).norm() < 1e-10);
    }

    #[test]
    fn test_weierstrass_product_simple() {
        // Product for zeros at 1 and -1
        let wp = WeierstrassProduct::new(0, vec![c(1.0, 0.0), c(-1.0, 0.0)], 1);
        // At z=0, should be E_1(0)*E_1(0) = 1
        assert!((wp.evaluate(c(0.0, 0.0)) - c(1.0, 0.0)).norm() < 1e-10);
        // At z=1, should be 0
        assert!(wp.evaluate(c(1.0, 0.0)).norm() < 1e-6);
    }

    #[test]
    fn test_compute_genus() {
        // Finitely many zeros: genus 0
        let zeros = vec![c(1.0, 0.0), c(2.0, 0.0), c(3.0, 0.0)];
        assert_eq!(WeierstrassProduct::compute_genus(&zeros), 0);
    }

    #[test]
    fn test_hadamard_factorization() {
        let zeros = vec![c(1.0, 0.0), c(-1.0, 0.0), c(0.0, 1.0)];
        let wp = hadamard_factorization(zeros.clone(), 0, 1.0);
        for z in &zeros {
            assert!(wp.evaluate(*z).norm() < 1e-4);
        }
    }

    #[test]
    fn test_fundamental_theorem_cubic() {
        // z^3 - 1 = 0 has roots 1, e^{2πi/3}, e^{4πi/3}
        let coeffs = [1.0, 0.0, 0.0, -1.0];
        let roots = fundamental_theorem_of_algebra(&coeffs).unwrap();
        assert_eq!(roots.len(), 3);
        // Check each root
        for r in &roots {
            let val: Complex64 = r * r * r;
            assert!((val - c(1.0, 0.0)).norm() < 0.1);
        }
    }

    #[test]
    fn test_compute_type_exp() {
        let f = |z: Complex64| z.exp();
        let radii: Vec<f64> = (1..8).map(|r| r as f64).collect();
        let sigma = compute_type(&f, 1.0, &radii, 100);
        assert!(sigma > 0.0);
    }
}
