//! Invariants of the single-track solver (src/bicycle.rs).
//!
//! The reduction test is the anchor. Give the bicycle the point mass's exact grip -- the same
//! mu, no load sensitivity, no load transfer, aero split like the weight split, equal
//! longitudinal/lateral ratio, and let both axles drive -- and a steady corner is the point
//! mass's friction ellipse again: each axle uses the same share of its own ellipse, so the
//! axle forces add up to the whole car's and the yaw moment balances by itself. The speed is
//! then the closed-form root `steady_state_x` already uses for the point-mass tests, which
//! shares no code with this solver.

mod common;

use common::{car, circle_curvature, steady_state_x};
use f1_lap_sim::bicycle::{solve_bicycle, BicycleConfig, BicycleSolution};
use f1_lap_sim::optimal::SolveInputs;
use f1_lap_sim::solver::CarParams;
use f1_lap_sim::vehicle::VehicleParams;

const RADIUS_M: f64 = 50.0;

fn inputs<'a>(curvature: &'a [f64], params: &'a CarParams) -> SolveInputs<'a> {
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

/// The bicycle given exactly the point mass's grip (see the module comment).
fn point_mass_equivalent(p: &CarParams) -> BicycleConfig {
    let base = VehicleParams::f1_2018();
    BicycleConfig {
        vehicle: VehicleParams {
            cg_height: 0.0,
            aero_front: base.front_weight,
            mu0: p.mu_lat,
            k_axle: 0.0,
            mu_lon_ratio: p.mu_lon / p.mu_lat,
            lift_to_drag: p.c_l / p.c_d,
            ..base
        },
        awd: true,
        ..BicycleConfig::default()
    }
}

fn solve(p: &CarParams, cfg: &BicycleConfig, half_width: f64) -> BicycleSolution {
    solve_on_circle(p, cfg, RADIUS_M, half_width)
}

fn solve_on_circle(p: &CarParams, cfg: &BicycleConfig, radius: f64, half_width: f64) -> BicycleSolution {
    let curvature = circle_curvature(radius);
    let n_full = curvature.len();
    let bound_s: Vec<f64> = (0..n_full).map(|i| i as f64).collect();
    solve_bicycle(
        &inputs(&curvature, p),
        &bound_s,
        &vec![half_width; n_full],
        &vec![-half_width; n_full],
        cfg,
    )
    .expect("bicycle solve failed")
}

/// Relative lap-time excess of the point-mass-equivalent bicycle over the closed form.
fn reduction_gap(p: &CarParams, radius: f64) -> f64 {
    let half_width = 0.01;
    let sol = solve_on_circle(p, &point_mass_equivalent(p), radius, half_width);
    let r = radius - half_width; // the fastest closed line is the inside edge
    let expected = 2.0 * std::f64::consts::PI * r / steady_state_x(1.0 / r, p).sqrt();
    (sol.lap_time - expected) / expected
}

/// With identical grip the bicycle is *slower* than the point mass, and the gap grows with
/// speed (0.96% at R = 50 m, 3.7% at R = 80 m, where the downforce-heavy car corners at
/// 70 m/s). That is cornering drag, which the point mass cannot have: the car crabs (about 5
/// deg here), and the steered front force points partly backwards, so the tyres must supply
/// far more longitudinal force than the aerodynamic drag alone. At R = 50 m the solution's
/// axles deliver 5.5 m/s^2 against 2.2 m/s^2 of drag, and that extra demand eats the friction
/// ellipse. (Read off the solver's own output, not derived independently.)
///
/// What is asserted is what is solid: the point mass is a bound the bicycle must not beat, the
/// deficit is a few percent rather than tens, and the extra longitudinal demand is really there.
#[test]
fn point_mass_grip_gives_a_slightly_slower_bicycle_by_cornering_drag() {
    let p = car();
    for radius in [50.0, 65.0, 80.0] {
        let half_width = 0.01;
        let sol = solve_on_circle(&p, &point_mass_equivalent(&p), radius, half_width);
        let r = radius - half_width; // the fastest closed line is the inside edge
        let expected = 2.0 * std::f64::consts::PI * r / steady_state_x(1.0 / r, &p).sqrt();
        let gap = (sol.lap_time - expected) / expected;
        println!("R={radius}: bicycle {:.4}s, point mass {expected:.4}s, gap {:+.3}%", sol.lap_time, 100.0 * gap);
        assert!(gap > 0.0, "R={radius}: the bicycle ({:.4}s) beat the point mass ({expected:.4}s)", sol.lap_time);
        assert!(gap < 0.05, "R={radius}: gap {:+.2}% is more than cornering drag can explain", 100.0 * gap);

        let i = 3;
        let drag = p.c_d * sol.u[i] * sol.u[i];
        let tyre_fx = sol.fx_front[i] + sol.fx_rear[i];
        assert!(tyre_fx > 1.5 * drag, "R={radius}: tyres supply {tyre_fx:.2} for {drag:.2} of drag -- no cornering drag?");
    }
}

/// Widening the corridor can only add feasible lines.
#[test]
fn wider_corridor_is_never_slower() {
    let p = car();
    let cfg = BicycleConfig::default();
    let mut previous = f64::INFINITY;
    for half_width in [0.01, 1.0, 3.0] {
        let t = solve(&p, &cfg, half_width).lap_time;
        assert!(t <= previous + 1e-4, "half-width {half_width} m gave {t:.5}s after {previous:.5}s");
        previous = t;
    }
}

/// A bicycle that cannot drive the front axle cannot be faster than one that can.
#[test]
fn rear_drive_is_never_faster_than_all_wheel_drive() {
    let p = car();
    let rwd = solve(&p, &BicycleConfig::default(), 1.0).lap_time;
    let awd = solve(&p, &BicycleConfig { awd: true, ..BicycleConfig::default() }, 1.0).lap_time;
    assert!(awd <= rwd + 1e-4, "AWD {awd:.5}s slower than RWD {rwd:.5}s");
}

/// A physical solution stays inside the tyre model's range: slip near the curve's peak (~8 deg)
/// and the steer-rate bound respected.
#[test]
fn slip_and_steer_rate_stay_in_range() {
    let p = car();
    let cfg = BicycleConfig::default();
    let sol = solve(&p, &cfg, 2.0);
    let max = |v: &[f64]| v.iter().fold(0.0_f64, |a, x| a.max(x.abs()));
    assert!(max(&sol.alpha_front).to_degrees() < 20.0, "front slip {}", max(&sol.alpha_front).to_degrees());
    assert!(max(&sol.alpha_rear).to_degrees() < 20.0, "rear slip {}", max(&sol.alpha_rear).to_degrees());
    assert!(max(&sol.steer_rate) <= cfg.steer_rate + 1e-6);
    assert!(sol.load_front.iter().chain(&sol.load_rear).all(|&n| n > 0.5 - 1e-6), "an axle unloaded");
}
