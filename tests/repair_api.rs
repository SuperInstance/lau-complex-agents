use lau_complex_agents::conformal_map::MobiusTransformation;
use lau_complex_agents::contour::{winding_number, CircleContour};
use lau_complex_agents::entire::fundamental_theorem_of_algebra;
use lau_complex_agents::potential::DiscreteMeasure;
use num_complex::Complex64;

fn c(re: f64, im: f64) -> Complex64 {
    Complex64::new(re, im)
}

/// Polynomials built from known roots, expanded by hand.
#[test]
fn roots_of_random_non_monic_polynomials() {
    let mut seed = 7u64;
    let mut next = move || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((seed >> 33) % 41) as f64 / 4.0 - 5.0
    };
    for case in 0..200 {
        let want: Vec<f64> = (0..1 + case % 6)
            .map(|i| next() + 13.0 * i as f64)
            .collect();
        let mut poly = vec![3.0 + next().abs()];
        for &r in &want {
            poly.push(0.0);
            for i in (1..poly.len()).rev() {
                poly[i] -= r * poly[i - 1];
            }
        }
        let got = fundamental_theorem_of_algebra(&poly).unwrap();
        for r in want {
            let best = got.iter().map(|z| (z - r).norm()).fold(f64::MAX, f64::min);
            assert!(best < 1e-6, "case {case} root {r}: {best}");
        }
    }
    assert!(fundamental_theorem_of_algebra(&[0.0, 0.0]).is_err());
    assert!(fundamental_theorem_of_algebra(&[f64::NAN, 1.0]).is_err());
}

#[test]
fn three_points_go_to_three_points() {
    let z = [c(0., 0.), c(1., 0.), c(0., 2.)];
    let w = [c(3., 1.), c(-1., 0.), c(2., 2.)];
    let m = MobiusTransformation::from_three_points(z[0], z[1], z[2], w[0], w[1], w[2]).unwrap();
    for i in 0..3 {
        assert!((m.apply(z[i]) - w[i]).norm() < 1e-9, "{}", m.apply(z[i]));
    }
}

#[test]
fn a_point_on_the_contour_has_no_winding_number() {
    let unit = CircleContour::new(c(0., 0.), 1.0);
    assert_eq!(winding_number(&unit, c(0., 0.), 100), Some(1));
    assert_eq!(winding_number(&unit, c(3., 0.), 100), Some(0));
    assert_eq!(winding_number(&unit, c(1., 0.), 100), None);
}

#[test]
fn one_atom_has_no_capacity_estimate() {
    assert!(DiscreteMeasure::uniform(vec![c(0., 0.)])
        .capacity()
        .is_nan());
}
