use lau_complex_agents::contour::*;
use lau_complex_agents::entire::check_liouville;
use lau_complex_agents::harmonic::harmonic_conjugate;
use lau_complex_agents::holomorphic::PowerSeries;
use lau_complex_agents::julia::*;
use lau_complex_agents::potential::*;
use lau_complex_agents::residue::*;
use lau_complex_agents::riemann_surface::RiemannSurface;
use num_complex::Complex64;

fn c(re: f64, im: f64) -> Complex64 {
    Complex64::new(re, im)
}

fn near(a: Complex64, b: Complex64, tol: f64) -> bool {
    (a - b).norm() < tol
}

#[test]
fn polygon_integral_of_one_over_z() {
    let square = PolygonContour::new(vec![c(1., -1.), c(1., 1.), c(-1., 1.), c(-1., -1.)]);
    let got = contour_integral(&|z| 1.0 / z, &square, 4001);
    assert!(near(got, c(0., 2. * std::f64::consts::PI), 1e-5), "{got}");
}

#[test]
fn gradient_matches_finite_differences() {
    let atoms = [(c(0.3, -0.2), 0.7), (c(-1.0, 0.5), 0.3)];
    let z = c(0.9, 0.8);
    let u = |z| logarithmic_potential(z, &atoms);
    let h = 1e-6;
    let want = c(
        (u(z + h) - u(z - h)) / (2. * h),
        (u(z + c(0., h)) - u(z - c(0., h))) / (2. * h),
    );
    assert!(near(potential_gradient(z, &atoms), want, 1e-6));
}

#[test]
fn potential_at_an_atom_is_minus_infinity() {
    assert_eq!(
        logarithmic_potential(c(0., 0.), &[(c(0., 0.), 1.0)]),
        f64::NEG_INFINITY
    );
}

#[test]
fn laurent_coefficients_are_indexed_as_documented() {
    // 3/z^2 + 5/z + 7 + 11 z
    let f = |z: Complex64| 3.0 / (z * z) + 5.0 / z + 7.0 + 11.0 * z;
    let (neg, pos) = laurent_coefficients(&f, c(0., 0.), 0.5, 1.5, 2, 1);
    assert!(
        near(neg[0], c(3., 0.), 1e-9) && near(neg[1], c(5., 0.), 1e-9),
        "{neg:?}"
    );
    assert!(
        near(pos[0], c(7., 0.), 1e-9) && near(pos[1], c(11., 0.), 1e-9),
        "{pos:?}"
    );
}

#[test]
fn simple_pole_residue_with_a_regular_part() {
    let got = residue(&|z| 2.0 / z + 100.0, c(0., 0.), 1, 1e-2);
    assert!(near(got, c(2., 0.), 1e-9), "{got}");
}

#[test]
fn a_branch_point_is_not_called_essential_or_a_pole() {
    let got = classify_singularity(&|z| z.sqrt(), c(0., 0.), 1e-3);
    assert_ne!(got, SingularityType::Essential);
    assert_ne!(got, SingularityType::Removable);
}

#[test]
fn geometric_series_has_radius_one_half() {
    let s = PowerSeries::new(c(0., 0.), (0..40).map(|n| c(2f64.powi(n), 0.)).collect());
    assert!((s.radius_of_convergence().unwrap() - 0.5).abs() < 1e-9);
}

#[test]
fn conjugate_of_x2_minus_y2_is_2xy() {
    let got = harmonic_conjugate(&|x, y| x * x - y * y, 0., 0., 1.0, 2.0, 1e-3);
    assert!((got - 4.0).abs() < 1e-6, "{got}");
}

#[test]
fn nothing_sampled_is_not_a_pass() {
    let one = |_: Complex64| c(1., 0.);
    let unit = CircleContour::new(c(0., 0.), 1.0);
    assert!(!cauchy_theorem_check(&one, &unit, 0, 1e-6));
    assert!(!rouche_check(&one, &one, &unit, 0));
    assert!(!check_liouville(&one, &[], 10).0);
    assert!(!superharmonic_check(&|_| 0.0, &|_| 0.0, &[]));
    // z has constant modulus on a circle but is not constant.
    assert!(!check_liouville(&|z| z, &[1.0], 64).0);
}

#[test]
fn nan_is_not_in_the_mandelbrot_set() {
    assert!(!mandelbrot_membership(c(f64::NAN, 0.), 50, 2.0).0);
    assert!(find_periodic_points(c(0., 0.), 0, 8).is_empty());
}

#[test]
fn the_negative_axis_is_on_the_square_root_cut() {
    let cut = &RiemannSurface::sqrt_surface().branch_cuts[0];
    assert!(cut.is_on_cut(c(-2., 0.), 1e-9));
    assert!(!cut.is_on_cut(c(2., 0.), 1e-9));
}

#[test]
fn distance_estimate_is_near_the_true_distance() {
    // c = 1 is 0.75 from the cusp at 1/4; the estimate is within a factor 4.
    let d = mandelbrot_distance(c(1., 0.), 100, 1e6);
    assert!(d > 0.75 / 4.0 && d < 0.75 * 4.0, "{d}");
}

#[test]
fn a_slowly_attracting_point_is_attracting() {
    assert_eq!(
        classify_fixed_point(c(0.995, 0.)),
        FixedPointType::Attracting
    );
    assert_eq!(classify_fixed_point(c(0., 1.)), FixedPointType::Parabolic);
}
