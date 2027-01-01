//! Residue calculus, Laurent series, pole classification, argument principle

use num_complex::Complex64;

/// Classify the type of singularity of f at z0.
#[derive(Debug, Clone, PartialEq)]
pub enum SingularityType {
    Removable,
    Pole {
        order: usize,
    },
    Essential,
    NotIsolated,
    /// The samples do not settle the question.
    Unknown,
}

/// Residue at `z0`, as (1/2 pi i) times the integral of `f` around the circle of
/// radius `h`. No other singularity may lie inside or near that circle. `order`
/// is the expected pole order; 0 means `f` is analytic there and gives 0.
/// NaN if `h` is not positive and finite.
pub fn residue(
    f: &dyn Fn(Complex64) -> Complex64,
    z0: Complex64,
    order: usize,
    h: f64,
) -> Complex64 {
    if !(h > 0.0 && h.is_finite()) {
        return Complex64::new(f64::NAN, f64::NAN);
    }
    if order == 0 {
        return Complex64::new(0.0, 0.0);
    }
    circle_coefficient(&samples(f, z0, h), 1) * h
}

const SAMPLES: usize = 256;

fn samples(f: &dyn Fn(Complex64) -> Complex64, z0: Complex64, r: f64) -> Vec<Complex64> {
    (0..SAMPLES)
        .map(|j| {
            let theta = 2.0 * std::f64::consts::PI * j as f64 / SAMPLES as f64;
            f(z0 + Complex64::from_polar(r, theta))
        })
        .collect()
}

/// The mean of `values[j] * e^(i k theta_j)`: the Laurent coefficient a_(-k)
/// times r^(-k).
fn circle_coefficient(values: &[Complex64], k: i64) -> Complex64 {
    let n = values.len() as i64;
    let sum: Complex64 = values
        .iter()
        .enumerate()
        .map(|(j, v)| {
            let turn = (k * j as i64).rem_euclid(n) as f64 / n as f64;
            v * Complex64::from_polar(1.0, 2.0 * std::f64::consts::PI * turn)
        })
        .sum();
    sum / n as f64
}

/// Classify from the Laurent coefficients on the circles of radius `h` and `h/2`.
/// This is a numerical estimate: a principal part below 1e-8 of the function's
/// size is not seen. `Unknown` when the two circles disagree, a value is not
/// finite, or the function is not smooth on a circle (branch cut, another
/// singularity near it).
pub fn classify_singularity(
    f: &dyn Fn(Complex64) -> Complex64,
    z0: Complex64,
    h: f64,
) -> SingularityType {
    if !(h > 0.0 && h.is_finite()) {
        return SingularityType::Unknown;
    }
    let at = |r: f64| {
        let values = samples(f, z0, r);
        if values.iter().any(|v| !v.is_finite()) {
            return SingularityType::Unknown;
        }
        let size = values.iter().fold(0.0_f64, |m, v| m.max(v.norm()));
        let seen = |k: i64| circle_coefficient(&values, k).norm() > 1e-8 * size;
        let half = SAMPLES as i64 / 2;
        if (64..=half).any(|k| seen(k) || seen(-k)) {
            return SingularityType::Unknown;
        }
        match (1..64).rev().find(|&k| seen(k)) {
            None => SingularityType::Removable,
            Some(k) if k <= 16 => SingularityType::Pole { order: k as usize },
            Some(_) => SingularityType::Essential,
        }
    };
    let outer = at(h);
    if at(h / 2.0) == outer {
        outer
    } else {
        SingularityType::Unknown
    }
}

/// Laurent coefficients on the circle midway between the two radii:
/// `([a_-n_negative, .., a_-1], [a_0, .., a_n_positive])`. Both are empty if the
/// radii are not `0 <= inner < outer` or a count is over 100.
pub fn laurent_coefficients(
    f: &dyn Fn(Complex64) -> Complex64,
    z0: Complex64,
    inner_radius: f64,
    outer_radius: f64,
    n_negative: usize,
    n_positive: usize,
) -> (Vec<Complex64>, Vec<Complex64>) {
    let radius = (inner_radius + outer_radius) / 2.0;
    let ordered = inner_radius >= 0.0 && inner_radius < outer_radius && radius.is_finite();
    if !ordered || n_negative > 100 || n_positive > 100 {
        return (Vec::new(), Vec::new());
    }
    let values = samples(f, z0, radius);
    let a = |n: i64| circle_coefficient(&values, -n) * radius.powi(-n as i32);
    (
        (-(n_negative as i64)..0).map(a).collect(),
        (0..=n_positive as i64).map(a).collect(),
    )
}

/// Zeros minus poles inside the contour. `None` when the quadrature does not
/// settle on a whole number (for instance a zero on the contour).
pub fn argument_principle(
    f: &dyn Fn(Complex64) -> Complex64,
    f_prime: &dyn Fn(Complex64) -> Complex64,
    contour: &dyn crate::contour::Contour,
    n_points: usize,
) -> Option<i64> {
    let integrand = |z: Complex64| f_prime(z) / f(z);
    crate::contour::whole_turns(&integrand, contour, n_points)
}

/// Rouche's theorem: if |f(z) - g(z)| < |f(z)| on γ, then f and g have the same number of zeros inside γ.
pub fn rouche_check(
    f: &dyn Fn(Complex64) -> Complex64,
    g: &dyn Fn(Complex64) -> Complex64,
    contour: &dyn crate::contour::Contour,
    n_points: usize,
) -> bool {
    if n_points == 0 || n_points > crate::contour::MAX_POINTS {
        return false;
    }
    let dt = 1.0 / n_points as f64;
    for k in 0..n_points {
        let t = (k as f64 + 0.5) * dt;
        let z = contour.evaluate(t);
        let fz = f(z);
        let gz = g(z);
        let holds = (fz - gz).norm() < fz.norm();
        if !holds {
            return false;
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::contour::CircleContour;

    fn c(re: f64, im: f64) -> Complex64 {
        Complex64::new(re, im)
    }

    #[test]
    fn test_residue_simple_pole() {
        // f(z) = 1/z, Res at 0 should be 1
        let f = |z: Complex64| 1.0 / z;
        let res = residue(&f, c(0.0, 0.0), 1, 1e-6);
        assert!((res - c(1.0, 0.0)).norm() < 0.1);
    }

    #[test]
    fn test_residue_double_pole() {
        // f(z) = 1/z^2, Res at 0 should be 0
        let f = |z: Complex64| 1.0 / (z * z);
        let res = residue(&f, c(0.0, 0.0), 2, 1e-6);
        assert!(res.norm() < 0.1);
    }

    #[test]
    fn test_classify_pole() {
        let f = |z: Complex64| 1.0 / z;
        let st = classify_singularity(&f, c(0.0, 0.0), 1e-6);
        match st {
            SingularityType::Pole { .. } => {}
            _ => panic!("Expected pole, got {:?}", st),
        }
    }

    #[test]
    fn test_classify_removable() {
        // f(z) = sin(z)/z at z=0 is removable
        let f = |z: Complex64| z.sin() / z;
        let st = classify_singularity(&f, c(0.0, 0.0), 1e-4);
        assert_eq!(st, SingularityType::Removable);
    }

    #[test]
    fn test_argument_principle() {
        // f(z) = z^2 - 1 has 2 zeros inside |z|=2
        let f = |z: Complex64| z * z - 1.0;
        let fp = |z: Complex64| 2.0 * z;
        let circle = CircleContour::new(c(0.0, 0.0), 2.0);
        let n = argument_principle(&f, &fp, &circle, 10000);
        assert_eq!(n, Some(2));
    }

    #[test]
    fn test_rouche_check() {
        // f(z) = z^3, g(z) = z^3 + z on |z|=2
        // |g-f| = |z| = 2 < |z^3| = 8 on |z|=2, so same zeros
        let f = |z: Complex64| z * z * z;
        let g = |z: Complex64| z * z * z + z;
        let circle = CircleContour::new(c(0.0, 0.0), 2.0);
        assert!(rouche_check(&f, &g, &circle, 1000));
    }

    #[test]
    fn test_laurent_coefficients() {
        // f(z) = 1/z = z^(-1), should have a_{-1} = 1
        let f = |z: Complex64| 1.0 / z;
        let (neg, _pos) = laurent_coefficients(&f, c(0.0, 0.0), 0.5, 1.5, 3, 3);
        // neg[0]=a_{-3}, neg[1]=a_{-2}, neg[2]=a_{-1} ≈ 1
        assert!((neg[2] - c(1.0, 0.0)).norm() < 1.0);
    }

    #[test]
    fn test_residue_e_z_over_z() {
        // f(z) = e^z / z, Res at 0 = e^0 = 1
        let f = |z: Complex64| z.exp() / z;
        let res = residue(&f, c(0.0, 0.0), 1, 1e-6);
        assert!((res - c(1.0, 0.0)).norm() < 0.2);
    }
}
