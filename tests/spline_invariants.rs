//! Invariants of the B-spline racing-line solver (src/spline_line.rs).
//!
//! The circle is the one track whose racing line has a closed form: lap time is
//! length / speed with both rising with the line's radius r, speed as sqrt(r) (grip-limited),
//! so time ~ sqrt(r) and the fastest closed line sits on the inside edge of the corridor.
//! That gives an answer that shares no code with the solver, including its geometry.

mod common;

use common::{car, circle_curvature, steady_state_x};
use f1_lap_sim::optimal::SolveInputs;
use f1_lap_sim::spline_line::solve_racing_line_spline;

const RADIUS_M: f64 = 50.0;
const KNOT_M: f64 = 12.0;

fn inputs<'a>(curvature: &'a [f64], params: &'a f1_lap_sim::solver::CarParams) -> SolveInputs<'a> {
    SolveInputs {
        curvature,
        full_ds: 1.0,
        params,
        spacing: 5.0,
        drs_s: &[],
        drs_open: &[],
        omega_max: None,
        ers_budget: None,
    }
}

fn solve(half_width: f64) -> f1_lap_sim::optimal::RacingLineSolution {
    let p = car();
    let curvature = circle_curvature(RADIUS_M);
    let n_full = curvature.len();
    let bound_s: Vec<f64> = (0..n_full).map(|i| i as f64).collect();
    let left = vec![half_width; n_full];
    let right = vec![-half_width; n_full];
    solve_racing_line_spline(&inputs(&curvature, &p), &bound_s, &left, &right, KNOT_M)
        .expect("spline racing-line solve failed")
}

/// Positive offset is toward the centre of curvature (h = 1 - n*kappa_ref), so the best line
/// is n = +w, a circle of radius R - w.
#[test]
fn circle_racing_line_is_the_inside_edge_in_closed_form() {
    let p = car();
    for half_width in [0.01, 1.0, 2.0] {
        let r = RADIUS_M - half_width;
        let x = steady_state_x(1.0 / r, &p);
        let expected = 2.0 * std::f64::consts::PI * r / x.sqrt();
        let sol = solve(half_width);
        // The reference circle's circumference is rounded to whole metres and the grid, so a
        // 1e-3 relative band is the honest resolution; a geometry bug (wrong sign, wrong q)
        // moves this by w/R = 2-4%.
        assert!(
            (sol.lap_time - expected).abs() / expected < 1e-3,
            "w={half_width}: solver {:.4}s vs closed form {expected:.4}s",
            sol.lap_time
        );
        let mean_n = sol.n_profile.iter().sum::<f64>() / sol.n_profile.len() as f64;
        assert!(
            (mean_n - half_width).abs() < 0.02 * half_width.max(0.1),
            "w={half_width}: mean offset {mean_n:.3} m, expected the inside edge"
        );
    }
}

/// Widening the corridor can only add feasible lines.
#[test]
fn wider_corridor_is_never_slower() {
    let mut previous = f64::INFINITY;
    for half_width in [0.01, 1.0, 2.0, 4.0] {
        let t = solve(half_width).lap_time;
        assert!(t <= previous + 1e-6, "half-width {half_width} m gave {t:.6}s after {previous:.6}s");
        previous = t;
    }
}

/// The reported heading error is the path's own direction, atan(n'/h): zero on a constant
/// offset, and it must stay inside the domain guard the node-offset solver also asserts.
#[test]
fn heading_stays_clear_of_the_domain_guard() {
    let sol = solve(2.0);
    let worst = sol.xi.iter().fold(0.0_f64, |a, v| a.max(v.abs()));
    assert!(worst < 1.2 - 0.1, "heading {worst} rad is against the 1.2 rad guard");
}
