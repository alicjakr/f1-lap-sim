//! Single-track vehicle: axle loads and a load-sensitive tyre, per unit of car mass.
//!
//! Step 1 of the point-mass -> bicycle-model move (see results/DISCUSSION.md). Nothing in the
//! solvers uses this yet; it is the grip law the dynamic model will stand on, and it is built
//! and tested on its own so that step 2 inherits something already checked.
//!
//! The point-mass solver's grip is `a_lat = mu_lat*(G + c_l*v^2)` with `c_l` a lumped fit
//! parameter: it absorbs downforce, any error in mu, and load sensitivity all at once, which is
//! why `derive_downforce.py`'s values are not downforce estimates. Here those are separate:
//!
//!   * downforce is physical: `c_l = lift_to_drag * c_d`, `c_d` coming from each circuit's top
//!     speed (grip-independent), split front/rear by `aero_front`;
//!   * each axle carries `N_i` (m/s^2, i.e. force per unit *total* mass): its static share,
//!     plus its downforce share, plus longitudinal load transfer;
//!   * each axle's tyres give `mu(N_i)*N_i` of lateral force, with `mu` falling as the load
//!     rises: `mu(N) = mu0 - k*(N - N_static)`.
//!
//! Everything is per unit mass, as in `solver.rs` / `optimal.rs`, so the mass cancels. Only the
//! yaw dynamics (step 2) will need it back.
//!
//! Source of the numbers: TUM's public F1 parameter set (TUMFTM/laptime-simulation,
//! `F1_Shanghai.ini`, LGPL-3.0) for geometry, aero split and tyre slope; `mu0` from
//! `python_scripts/fit_tyre_law.py` against the 184 driver apexes. Both ends are single-track
//! quantities: there is no left/right load transfer, so the load sensitivity here is the
//! axle's, not each tyre's.

pub use crate::api::MASS_KG;

pub const G: f64 = 9.81; // must match solver.rs / optimal.rs

#[derive(Clone, Debug)]
pub struct VehicleParams {
    pub wheelbase: f64,    // m
    pub front_weight: f64, // static share of the weight on the front axle, = lr / wheelbase
    pub cg_height: f64,    // m
    pub aero_front: f64,   // share of the downforce on the front axle
    pub mu0: f64,          // lateral grip coefficient at the axle's static load
    pub k_axle: f64,       // loss of mu per m/s^2 of load added to an axle (per unit total mass)
    pub mu_lon_ratio: f64, // longitudinal / lateral peak grip, for the combined-slip ellipse
    pub lift_to_drag: f64, // Cl/Cd of the whole car; c_l = lift_to_drag * c_d
}

impl VehicleParams {
    /// A 2018 car. Geometry, aero split, lift/drag and the tyre slope are TUM's; `mu0` is the
    /// median-apex fit (see the module comment and fit_tyre_law.py for what that does and does
    /// not mean).
    pub fn f1_2018() -> Self {
        let (lf, lr) = (1.968, 1.632); // CG to front / rear axle
        let (cza_f, cza_r, cda) = (2.20, 2.68, 1.56); // m^2
        VehicleParams {
            wheelbase: lf + lr,
            front_weight: lr / (lf + lr),
            cg_height: 0.335,
            aero_front: cza_f / (cza_f + cza_r),
            // Median-apex fit with k pinned to TUM's slope: 2.11 (2.15 with Cl/Cd = 2.9), against
            // TUM's own static value of ~2.0. The 60th percentile gives 2.3; the 75th, which
            // curvature artefacts contaminate, 2.7-2.8. Held at the lower bound on purpose: an
            // apex is where the driver *was*, not necessarily where the car could be.
            mu0: 2.1,
            // TUM: dmu/dFz = -5e-5 per N on a tyre load; the same slope per m/s^2 of load per
            // unit mass is that times the simulated car's mass (Fz = m*N), not TUM's.
            k_axle: 5.0e-5 * MASS_KG,
            // Two published sources disagree: TUM's mux/muy (front 1.65/1.85, rear 1.95/2.15)
            // give 0.89-0.91; Perantoni & Limebeer's 2013-car tyre table gives 0.97 at both of
            // its reference loads, which is also api.rs's 1.55/1.6. Telemetry (measure_ggv.py
            // --all, p90 braking 1.35-1.47 per unit load flat over 40-65 m/s, against apex
            // mu_y of ~1.6-2.5) puts it at 0.6-0.95, i.e. it cannot separate the two, and both
            // sides are lower bounds. Kept at TUM's, the 2018 car; step 2 should report lap
            // time at 0.85 / 0.90 / 0.97 rather than treat any as settled.
            mu_lon_ratio: 0.90,
            lift_to_drag: (cza_f + cza_r) / cda,
        }
    }

    /// Static axle loads (front, rear), m/s^2 per unit total mass.
    pub fn static_loads(&self) -> (f64, f64) {
        (G * self.front_weight, G * (1.0 - self.front_weight))
    }

    /// Downforce coefficient per unit mass implied by a circuit's drag coefficient.
    pub fn lift_coefficient(&self, c_d: f64) -> f64 {
        self.lift_to_drag * c_d
    }

    /// Axle loads (front, rear) at speed `v` with net longitudinal acceleration `a_x`
    /// (positive = speeding up, which moves load rearward). Always sum to `G + c_l*v^2`.
    pub fn axle_loads(&self, v: f64, a_x: f64, c_l: f64) -> (f64, f64) {
        let (nf0, nr0) = self.static_loads();
        let aero = c_l * v * v;
        let transfer = self.cg_height / self.wheelbase * a_x;
        (
            nf0 + self.aero_front * aero - transfer,
            nr0 + (1.0 - self.aero_front) * aero + transfer,
        )
    }

    /// Lateral grip coefficient of an axle carrying `load` that is `static_load` at rest.
    pub fn mu_lat(&self, load: f64, static_load: f64) -> f64 {
        self.mu0 - self.k_axle * (load - static_load)
    }

    /// Peak lateral force of an axle, per unit total mass: `mu(N)*N`.
    pub fn axle_lateral_capacity(&self, load: f64, static_load: f64) -> f64 {
        self.mu_lat(load, static_load) * load
    }

    /// The load at which an axle's capacity stops rising: `d(mu*N)/dN = 0`. Past it, more load
    /// would mean *less* force, which is the linear law outrunning its data, not tyre physics.
    pub fn capacity_peak_load(&self, static_load: f64) -> f64 {
        (self.mu0 + self.k_axle * static_load) / (2.0 * self.k_axle)
    }

    /// Total lateral acceleration the two axles can supply at `v` and `a_x`, or why they can't.
    /// Err if an axle has lifted, or is loaded past where the linear tyre law is meaningful.
    pub fn lateral_capacity(&self, v: f64, a_x: f64, c_l: f64) -> Result<f64, String> {
        let (nf, nr) = self.axle_loads(v, a_x, c_l);
        let (nf0, nr0) = self.static_loads();
        for (name, n, n0) in [("front", nf, nf0), ("rear", nr, nr0)] {
            if n <= 0.0 {
                return Err(format!("{name} axle unloaded (N = {n:.2}) at v = {v}, a_x = {a_x}"));
            }
            if n > self.capacity_peak_load(n0) {
                return Err(format!(
                    "{name} axle load {n:.1} is past the tyre law's capacity peak {:.1}",
                    self.capacity_peak_load(n0)
                ));
            }
        }
        Ok(self.axle_lateral_capacity(nf, nf0) + self.axle_lateral_capacity(nr, nr0))
    }

    /// Combined-slip use of one axle: `(fy/(mu_y*N))^2 + (fx/(mu_x*N))^2`, forces per unit
    /// total mass. Equals 1 on the friction ellipse (the `n = 2` shape the solver already uses).
    pub fn ellipse_usage(&self, fx: f64, fy: f64, load: f64, static_load: f64) -> f64 {
        let peak_y = self.axle_lateral_capacity(load, static_load);
        let peak_x = self.mu_lon_ratio * peak_y;
        (fy / peak_y).powi(2) + (fx / peak_x).powi(2)
    }

    /// The k a *total-load* fit (as measure_ggv.py / fit_tyre_law.py report) corresponds to when
    /// the same law is applied per axle: `k_total = k_axle * (w_f^2 + w_r^2)`.
    pub fn k_total_equivalent(&self) -> f64 {
        self.k_axle * (self.front_weight.powi(2) + (1.0 - self.front_weight).powi(2))
    }
}
