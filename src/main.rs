use std::env;
use std::path::Path;

use f1_lap_sim::{api, optimal, solver, track};

fn main() {
    // Track slug, e.g. "singapore" or "suzuka" — matches the <slug>_ prefix that
    // python_scripts/export_track.py writes, so both tracks' data can coexist under data/.
    let track_slug = env::args().nth(1).unwrap_or_else(|| "singapore".to_string());
    // "racingline" (default, primary solver) or "optimal" (fixed-line fallback and
    // racingline's correctness baseline) -- see README.md for the full CLI reference.
    let mode = env::args().nth(2).unwrap_or_else(|| "racingline".to_string());
    // Target collocation-point spacing in meters. 5 m rather than a coarser grid because
    // lap time is still converging above it: at 25 m the solve reads 1-2 s optimistic
    // (widely spaced samples skip curvature peaks), while 5 m is within ~0.1 s of the 1 m
    // answer and still solves in seconds (the racing line; the fixed line in well under one).
    let spacing: f64 = env::args().nth(3).and_then(|s| s.parse().ok()).unwrap_or(5.0);
    let curvature_debug_path = format!("data/{}_curvature_debug.csv", track_slug);
    let simulated_lap_optimal_path = format!("data/{}_simulated_lap_optimal.csv", track_slug);
    let simulated_lap_racingline_path = format!("data/{}_simulated_lap_racingline.csv", track_slug);
    let racingline_xy_path = format!("data/{}_racingline_path.csv", track_slug);
    let drs_zones_path = format!("data/{}_drs_zones.csv", track_slug);

    let geometry = api::load_track_curvature(&track_slug).unwrap_or_else(|e| panic!("{}", e));
    let (resampled, curvature) = (geometry.resampled, geometry.curvature);
    let ds = api::RESAMPLE_DS_M;
    track::export_curvature_csv(&curvature, ds, Path::new(&curvature_debug_path)).unwrap();

    println!("Input point count: {}, control points: {}, resampled point count: {}, total track length: {}", geometry.input_points, geometry.control_points, resampled.len(), resampled.len() as f64 * ds);
    println!("Minimum curvature: {}, maximum curvature: {}, average curvature: {}", curvature.iter().cloned().fold(f64::INFINITY, f64::min), curvature.iter().cloned().fold(f64::NEG_INFINITY, f64::max), curvature.iter().sum::<f64>() / curvature.len() as f64);

    // Car params (mass/tire/engine + per-circuit aero) -- see api::load_car_params and
    // README.md/DISCUSSION.md for sourcing.
    let parameters = api::load_car_params(&track_slug);

    // Per-point DRS-open flag along the same driven lap the geometry above came from (see
    // export_track.py's drs_zones.csv) -- missing for a track with no DRS export (e.g. one
    // exported before this feature existed), in which case every point falls back to
    // params.c_d (DRS always closed).
    let (drs_s, drs_open) = track::load_drs_zones(Path::new(&drs_zones_path)).unwrap_or_else(|_| (Vec::new(), Vec::new()));
    if mode == "optimal" {
        let (coarse_curvature, coarse_ds) = optimal::coarsen_periodic(&curvature, ds, spacing);
        let omega_max = api::steering_rate_limit(&track_slug, &coarse_curvature, coarse_ds);
        let inputs = optimal::SolveInputs {
            curvature: &curvature,
            full_ds: ds,
            params: &parameters,
            spacing,
            drs_s: &drs_s,
            drs_open: &drs_open,
            omega_max,
            ers_budget: Some(api::ERS_BUDGET_J_PER_KG),
        };
        let (v_final, obj_lap_time, ds_coarse) =
            optimal::solve_min_time(&inputs).unwrap_or_else(|e| panic!("{}", e));
        let minutes = (obj_lap_time / 60.0) as u32;
        let seconds = obj_lap_time % 60.0;
        println!("Lap time (optimal, objective value): {}:{:06.3}", minutes, seconds);
        let lap_time_check = solver::lap_time(&v_final, ds_coarse);
        println!("Lap time (recomputed from returned velocity profile): {:.3}s", lap_time_check);
        solver::export_velocity_csv(&v_final, ds_coarse, Path::new(&simulated_lap_optimal_path)).unwrap();
        return;
    }

    if mode == "racingline" {
        let result = api::solve_racing_line_for_track(&track_slug, spacing).unwrap_or_else(|e| panic!("{}", e));

        let minutes = (result.lap_time_s / 60.0) as u32;
        let seconds = result.lap_time_s % 60.0;
        println!("Lap time (racing line): {}:{:06.3}", minutes, seconds);
        println!("Lateral offset used: mean |n| = {:.2} m, max |n| = {:.2} m", result.mean_abs_n, result.max_abs_n);

        // n=0 is a feasible point of this same problem (it's exactly the fixed-line
        // problem), so the racing line can never come out slower -- a useful built-in
        // correctness check, not just a comparison.
        println!(
            "Fixed-line optimal lap time for comparison: {:.3}s (racing line should be <= this; delta = {:.3}s)",
            result.fixed_line_time_s, result.lap_time_s - result.fixed_line_time_s
        );

        let ds_coarse = result.s[1] - result.s[0];
        let velocity_ms: Vec<f64> = result.speed_kmh.iter().map(|v| v / 3.6).collect();
        solver::export_velocity_csv(&velocity_ms, ds_coarse, Path::new(&simulated_lap_racingline_path)).unwrap();

        let line = track::RacingLinePath {
            x_ref: &result.x_ref,
            y_ref: &result.y_ref,
            x_line: &result.x_line,
            y_line: &result.y_line,
            x_left: &result.x_left,
            y_left: &result.y_left,
            x_right: &result.x_right,
            y_right: &result.y_right,
            n_profile: &result.n_profile,
            velocity: &velocity_ms,
            ds: ds_coarse,
            u: &result.u,
            kappa: &result.kappa,
            a_lat: &result.a_lat,
            grip_usage: &result.grip_usage,
        };
        track::export_racing_line_csv(&line, Path::new(&racingline_xy_path)).unwrap();
        println!("Exported racing-line X/Y path -> {}", racingline_xy_path);

        return;
    }

    if mode == "splineline" {
        // Racing line with the offset as a B-spline (knots every `knot` m, argv[4], default 12).
        let knot: f64 = env::args().nth(4).and_then(|s| s.parse().ok()).unwrap_or(12.0);
        let (bound_s, mut n_left, mut n_right) =
            track::load_boundaries(Path::new(&format!("data/{}_track_boundaries.csv", track_slug))).unwrap();
        // Optional argv[5]: clamp the corridor to +-pin metres, to measure the weave (the gain
        // a line takes from a corridor too narrow to be worth anything).
        if let Some(pin) = env::args().nth(5).and_then(|s| s.parse::<f64>().ok()) {
            n_left.iter_mut().for_each(|v| *v = v.min(pin));
            n_right.iter_mut().for_each(|v| *v = v.max(-pin));
        }
        let (coarse_curvature, coarse_ds) = optimal::coarsen_periodic(&curvature, ds, spacing);
        let omega_max = api::steering_rate_limit(&track_slug, &coarse_curvature, coarse_ds);
        let inputs = optimal::SolveInputs {
            curvature: &curvature,
            full_ds: ds,
            params: &parameters,
            spacing,
            drs_s: &drs_s,
            drs_open: &drs_open,
            omega_max,
            ers_budget: Some(api::ERS_BUDGET_J_PER_KG),
        };
        let sol = f1_lap_sim::spline_line::solve_racing_line_spline(&inputs, &bound_s, &n_left, &n_right, knot)
            .unwrap_or_else(|e| panic!("{}", e));
        let max_n = sol.n_profile.iter().fold(0.0_f64, |a, n| a.max(n.abs()));
        println!("Lap time (spline racing line, {} m knots): {:.3}s, max |n| = {:.2} m", knot, sol.lap_time, max_n);
        return;
    }

    if mode == "bicycle" {
        // Single-track model on the spline line: <track> bicycle <spacing> [knot m] [pin m].
        // Experiment switches: BIKE_AWD=1 lets the front axle drive; NO_DRS=1 ignores DRS zones
        // (the CasADi prototype has none, so it is the like-for-like comparison).
        let knot: f64 = env::args().nth(4).and_then(|s| s.parse().ok()).unwrap_or(12.0);
        let (bound_s, mut n_left, mut n_right) =
            track::load_boundaries(Path::new(&format!("data/{}_track_boundaries.csv", track_slug))).unwrap();
        if let Some(pin) = env::args().nth(5).and_then(|s| s.parse::<f64>().ok()) {
            n_left.iter_mut().for_each(|v| *v = v.min(pin));
            n_right.iter_mut().for_each(|v| *v = v.max(-pin));
        }
        let (coarse_curvature, coarse_ds) = optimal::coarsen_periodic(&curvature, ds, spacing);
        let omega_max = api::steering_rate_limit(&track_slug, &coarse_curvature, coarse_ds);
        let no_drs = env::var("NO_DRS").is_ok();
        let inputs = optimal::SolveInputs {
            curvature: &curvature,
            full_ds: ds,
            params: &parameters,
            spacing,
            drs_s: if no_drs { &[] } else { &drs_s },
            drs_open: if no_drs { &[] } else { &drs_open },
            omega_max,
            ers_budget: Some(api::ERS_BUDGET_J_PER_KG),
        };
        let cfg = f1_lap_sim::bicycle::BicycleConfig {
            knot_spacing: knot,
            awd: env::var("BIKE_AWD").is_ok(),
            ..Default::default()
        };
        let sol = f1_lap_sim::bicycle::solve_bicycle(&inputs, &bound_s, &n_left, &n_right, &cfg)
            .unwrap_or_else(|e| panic!("{}", e));
        let max = |v: &[f64]| v.iter().fold(0.0_f64, |a, x| a.max(x.abs()));
        println!("Lap time (bicycle, {} m knots): {:.3}s", knot, sol.lap_time);
        println!(
            "peak slip F/R {:.1}/{:.1} deg, steer rate {:.2} of {} rad/s, max |n| {:.2} m, max |vy| {:.2} m/s",
            max(&sol.alpha_front).to_degrees(), max(&sol.alpha_rear).to_degrees(),
            max(&sol.steer_rate), cfg.steer_rate, max(&sol.n_profile), max(&sol.vy)
        );
        return;
    }

    panic!("unrecognized mode {:?} -- expected \"optimal\" or \"racingline\"", mode);
}
