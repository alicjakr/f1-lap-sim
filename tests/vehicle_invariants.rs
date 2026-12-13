//! Invariants of the single-track vehicle (src/vehicle.rs): load conservation, reduction to the
//! point-mass grip law, and the shape of the load-sensitive tyre.
//!
//! Like the solver tests these assert relationships that follow from the physics, not remembered
//! numbers, so they hold for any calibration of `mu0`/`k_axle`.

use f1_lap_sim::vehicle::{VehicleParams, G};

const C_L: f64 = 0.0047; // a typical circuit's lift coefficient per unit mass

fn car() -> VehicleParams {
    VehicleParams::f1_2018()
}

fn close(a: f64, b: f64, rel: f64) {
    assert!((a - b).abs() <= rel * a.abs().max(b.abs()).max(1.0), "{a} vs {b}");
}

/// Transfer moves load between the axles; it cannot create any.
#[test]
fn axle_loads_always_sum_to_the_total_load() {
    for v in [0.0, 20.0, 50.0, 90.0] {
        for a_x in [-5.0 * G, -G, 0.0, G, 2.0 * G] {
            let (nf, nr) = car().axle_loads(v, a_x, C_L);
            close(nf + nr, G + C_L * v * v, 1e-12);
        }
    }
}

/// At rest with no acceleration each axle carries its static share, and the grip coefficient is
/// mu0 there by definition -- so total capacity is mu0*G whatever the load sensitivity.
#[test]
fn at_rest_the_axles_carry_their_static_shares() {
    let p = car();
    let (nf, nr) = p.axle_loads(0.0, 0.0, C_L);
    let (nf0, nr0) = p.static_loads();
    close(nf, nf0, 1e-15);
    close(nr, nr0, 1e-15);
    close(nf0 + nr0, G, 1e-15);
    close(p.lateral_capacity(0.0, 0.0, C_L).unwrap(), p.mu0 * G, 1e-12);
}

/// With no load sensitivity, no transfer, and the downforce split matching the weight split, the
/// two axles must add up to exactly the point-mass ceiling mu*(G + c_l*v^2). This is what
/// connects the new model to the old one; if it fails, the loads or the sum are wrong.
#[test]
fn reduces_to_the_point_mass_ceiling() {
    let base = car();
    let p = VehicleParams {
        k_axle: 0.0,
        cg_height: 0.0,
        aero_front: base.front_weight,
        mu0: 1.6,
        ..base
    };
    for v in [0.0, 25.0, 60.0, 90.0] {
        for c_l in [0.003, 0.0047, 0.006] {
            close(p.lateral_capacity(v, 0.0, c_l).unwrap(), 1.6 * (G + c_l * v * v), 1e-12);
        }
    }
}

/// With a constant mu, load transfer only moves force capacity between the axles.
#[test]
fn without_load_sensitivity_transfer_changes_nothing() {
    let p = VehicleParams { k_axle: 0.0, ..car() };
    let reference = p.lateral_capacity(60.0, 0.0, C_L).unwrap();
    for a_x in [-4.0 * G, -G, G, 1.5 * G] {
        close(p.lateral_capacity(60.0, a_x, C_L).unwrap(), reference, 1e-12);
    }
}

/// With a falling mu(N), capacity is concave in the transfer: spreading load evenly beats
/// piling it on one axle. A second difference below zero is the signature.
#[test]
fn with_load_sensitivity_capacity_is_concave_in_transfer() {
    let p = car();
    let step = G;
    for v in [30.0, 60.0, 85.0] {
        for centre in [-2.0 * G, 0.0, G] {
            let c = |a_x: f64| p.lateral_capacity(v, a_x, C_L).unwrap();
            assert!(c(centre + step) + c(centre - step) - 2.0 * c(centre) < 0.0);
        }
    }
}

/// Where the maximum sits is not at zero transfer. Setting d(capacity)/d(transfer) = 0 gives
/// N_f - N_r = (static_f - static_r)/2: because the rear is the heavier axle, moving a little
/// load forward equalises the two and *raises* capacity, rather than lowering it as it would for
/// identical axles. Checked against a brute-force search, not the derived formula alone.
#[test]
fn capacity_peaks_where_the_load_difference_is_half_the_static_difference() {
    let p = car();
    let v = 50.0;
    let (nf0, nr0) = p.static_loads();
    let grid: Vec<f64> = (-300..=300).map(|i| i as f64 * 0.01 * G).collect(); // -3g..3g
    let best = grid
        .iter()
        .copied()
        .max_by(|a, b| {
            let (ca, cb) = (p.lateral_capacity(v, *a, C_L).unwrap(), p.lateral_capacity(v, *b, C_L).unwrap());
            ca.partial_cmp(&cb).unwrap()
        })
        .unwrap();
    let (nf, nr) = p.axle_loads(v, best, C_L);
    let step_in_load = p.cg_height / p.wheelbase * 0.01 * G; // load change per grid step
    assert!(((nf - nr) - (nf0 - nr0) / 2.0).abs() <= 2.0 * step_in_load);
    assert!(best != 0.0, "the maximum is not at zero transfer for unequal axles");
}

/// More speed means more downforce means more grip, all the way to top speed: the linear law
/// must stay on the rising side of its peak across everything a car reaches.
#[test]
fn capacity_rises_with_speed_throughout_the_working_range() {
    let p = car();
    for c_l in [0.0035, 0.0047, 0.0050] {
        let mut last = 0.0;
        for i in 0..=90 {
            let c = p.lateral_capacity(i as f64, 0.0, c_l).expect("inside the law's valid range");
            assert!(c > last, "capacity fell at {i} m/s with c_l = {c_l}");
            last = c;
        }
    }
}

/// The law is linear and is only meaningful while capacity is still rising with load. Past
/// that, or with a lifted axle, the model must refuse rather than return a plausible number.
#[test]
fn refuses_loads_outside_the_law() {
    let p = car();
    assert!(p.lateral_capacity(0.0, 10.0 * G, C_L).is_err(), "front axle unloaded");
    assert!(p.lateral_capacity(150.0, 0.0, 0.005).is_err(), "past the capacity peak");
}

/// The friction ellipse: 1 on each axis at the peak, 0 with no force, and monotone in between.
#[test]
fn ellipse_usage_is_one_on_the_axes() {
    let p = car();
    let (nf, _) = p.axle_loads(60.0, 0.0, C_L);
    let nf0 = p.static_loads().0;
    let peak = p.axle_lateral_capacity(nf, nf0);
    close(p.ellipse_usage(0.0, peak, nf, nf0), 1.0, 1e-12);
    close(p.ellipse_usage(p.mu_lon_ratio * peak, 0.0, nf, nf0), 1.0, 1e-12);
    assert_eq!(p.ellipse_usage(0.0, 0.0, nf, nf0), 0.0);
    assert!(p.ellipse_usage(0.5 * peak, 0.5 * peak, nf, nf0) < p.ellipse_usage(0.8 * peak, 0.5 * peak, nf, nf0));
}

/// fit_tyre_law.py fits k on the *total* load; the vehicle applies it per axle. When each axle
/// carries a fixed share of the load, the two must agree via k_total = k*(w_f^2 + w_r^2).
#[test]
fn per_axle_law_matches_the_total_load_fit() {
    let base = car();
    let p = VehicleParams { cg_height: 0.0, aero_front: base.front_weight, ..base };
    for v in [0.0, 30.0, 70.0, 90.0] {
        let n = G + C_L * v * v;
        close(
            p.lateral_capacity(v, 0.0, C_L).unwrap(),
            n * (p.mu0 - p.k_total_equivalent() * (n - G)),
            1e-12,
        );
    }
}

/// TUM's CzA/CdA are consistent with the lift coefficient the solver would derive: c_l =
/// (Cl/Cd)*c_d must reproduce 0.5*rho*CzA/m when c_d is TUM's own drag. A guard against a
/// transcription slip in the constants.
#[test]
fn lift_coefficient_reproduces_tums_own_downforce() {
    let (rho, cza, cda, mass) = (1.18, 2.20 + 2.68, 1.56, 733.0);
    close(car().lift_coefficient(0.5 * rho * cda / mass), 0.5 * rho * cza / mass, 1e-12);
}
