// Single-track (bicycle) racing line: port of python_scripts/proto_bicycle.py::solve_bike
// with the B-spline offset of spline_line.rs.
//
// The point mass (optimal.rs, spline_line.rs) grips with one friction ellipse and steers for
// free. This model has a front and a rear axle: lateral force comes from slip angles through
// a saturating tyre curve, load moves between axles with acceleration and downforce, grip
// falls with load (vehicle.rs), and the car has to yaw and sideslip to follow the line. What
// the point mass gets for nothing -- changing direction -- now costs slip and axle split.
//
// States per node (per unit mass, body axes):  u surge, vy sway, r yaw rate, delta steer.
// Controls: ddelta steer rate, fxf / fxr axle drive(+)/brake(-) force, pk MGU-K deployment.
// Independent variable is s along the reference line; with the car at offset n and heading
// error xi, ds_car/ds = 1/inv, inv = (1 - n*kappa_ref) / (u cos(xi) - vy sin(xi)).
//
//   d(state)/ds = d(state)/dt * inv                      (trapezoidal, per segment)
//   xi' = r*inv - kappa_ref                              (heading error rate)
//   xi(segment) = atan(n'/h) - atan(vy/u)                (velocity direction = path direction)
//
// The offset is the periodic cubic B-spline of spline_line.rs, so n and n' are exact. The
// heading error lives on segments (staggered grid): on nodes with trapezoid collocation it
// reproduces the odd-even null space DISCUSSION.md V6 found, which the prototype confirmed.
//
// Variables per node: u, vy, r, delta, ddelta, fxf, fxr, pk, n, inv, udot, vydot, rdot, xi
// (segment i -> i+1), theta (path direction on that segment); plus the M spline coefficients.
// The auxiliaries (n, inv, the three accelerations, xi, theta) are defined by one equality
// each so that every row touches at most 7 variables; see jet.rs for why that matters.
//
// Not modelled (same list as the prototype): left/right load transfer, a differential, brake
// bias (free), DRS-dependent downforce, tyre temperature. The tyre curve's B and C are an
// assumed shape (peak slip ~8 deg), not fitted.

use std::cell::RefCell;
use std::collections::{BTreeSet, HashMap};

use ipopt::*;

use crate::api::MASS_KG;
use crate::jet::{Jet, K};
use crate::optimal::{
    check_status, coarsen_periodic, initial_deployment, resample_bounds, resample_drs, solve_min_time,
    SolveInputs,
};
use crate::spline_line::{windows_at, Window};
use crate::vehicle::VehicleParams;

/// Yaw inertia, kg m^2. Perantoni & Limebeer (2014) Table 4: 450 for a 660 kg car, scaled by
/// m*L^2 to this car (see check_yaw_demand.py). Yaw inertia is a small claim on grip here:
/// scaling it x0.1 to x3 moves the lap by 0.1 s.
pub const IZ_KG_M2: f64 = 560.0;

#[derive(Clone, Debug)]
pub struct BicycleConfig {
    pub vehicle: VehicleParams,
    pub iz: f64,
    /// Pacejka-style Fy = D sin(C atan(B alpha)); the peak sits at tan(pi/(2C))/B (~8 deg).
    pub tyre_b: f64,
    pub tyre_c: f64,
    /// Spline knot spacing for the offset, m.
    pub knot_spacing: f64,
    /// Whether the front axle may drive. The point mass implicitly drives all wheels; the real
    /// car does not, so the default is rear-wheel drive.
    pub awd: bool,
    /// Road-wheel steer-rate bound, rad/s. An estimate (~0.8 for a driver turning 90 deg of
    /// wheel in 0.2 s); the lap time is insensitive to it (83.74/83.75/83.74 s at 1/0.5/3).
    pub steer_rate: f64,
}

impl Default for BicycleConfig {
    fn default() -> Self {
        BicycleConfig {
            vehicle: VehicleParams::f1_2018(),
            iz: IZ_KG_M2,
            tyre_b: 7.8,
            tyre_c: 1.9,
            knot_spacing: 12.0,
            awd: false,
            steer_rate: 1.0,
        }
    }
}

#[derive(Debug, Clone)]
pub struct BicycleSolution {
    pub lap_time: f64,
    pub ds: f64,
    /// Total speed sqrt(u^2 + vy^2).
    pub velocity: Vec<f64>,
    pub n_profile: Vec<f64>,
    pub u: Vec<f64>,
    pub vy: Vec<f64>,
    pub yaw_rate: Vec<f64>,
    pub steer: Vec<f64>,
    pub steer_rate: Vec<f64>,
    pub alpha_front: Vec<f64>,
    pub alpha_rear: Vec<f64>,
    pub fx_front: Vec<f64>,
    pub fx_rear: Vec<f64>,
    pub fy_front: Vec<f64>,
    pub fy_rear: Vec<f64>,
    pub load_front: Vec<f64>,
    pub load_rear: Vec<f64>,
    pub p_k: Vec<f64>,
}

// variable blocks, each `n` long; the spline coefficients follow
const B_U: usize = 0;
const B_VY: usize = 1;
const B_R: usize = 2;
const B_DL: usize = 3;
const B_DDL: usize = 4;
const B_FXF: usize = 5;
const B_FXR: usize = 6;
const B_PK: usize = 7;
const B_N: usize = 8;
const B_INV: usize = 9;
const B_UD: usize = 10;
const B_VYD: usize = 11;
const B_RD: usize = 12;
const B_XI: usize = 13;
const B_TH: usize = 14;
const BLOCKS: usize = 15;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Kind {
    UDot = 0,
    VyDot,
    RDot,
    Inv,
    DefU,
    DefVy,
    DefR,
    DefDl,
    Heading,
    XiDef,
    ThDef,
    EllFront,
    EllRear,
    NfPos,
    NrPos,
    Power,
    Tie,
    // below: not one-row-per-node
    Budget,
    Time,
}
const ROW_KINDS: usize = 17; // kinds that own a row per node

#[derive(Clone)]
struct Term {
    kind: Kind,
    i: usize,
    row: Option<usize>,
    vars: [usize; K],
    nv: usize,
}

struct Tyre {
    nf: Jet,
    nr: Jet,
    pyf: Jet,
    pyr: Jet,
    fyf: Jet,
    fyr: Jet,
}

#[derive(Clone)]
struct BicycleProblem {
    a_f: f64,
    b_r: f64,
    l: f64,
    iz_m: f64,
    h: f64,
    phi: f64,
    mu0: f64,
    k: f64,
    ratio: f64,
    c_l: f64,
    nf0: f64,
    nr0: f64,
    tyre_b: f64,
    tyre_c: f64,
    awd: bool,
    steer_rate: f64,
    p_ice: f64,
    p_mguk: f64,
    kappa: Vec<f64>,
    c_d: Vec<f64>,
    ds: f64,
    n: usize,
    m: usize,
    ers_budget: f64,
    n_left: Vec<f64>,
    n_right: Vec<f64>,
    node_win: Vec<Window>,
    mid_win: Vec<Window>,
    initial: Vec<f64>,
    terms: Vec<Term>,
    hess_pairs: Vec<(usize, usize)>,
    hess_pos: Vec<usize>,
    cache: RefCell<Option<(Vec<f64>, Vec<Jet>)>>,
}

fn offset(win: &Window, c: [Jet; 4]) -> (Jet, Jet, Jet) {
    let mut n0 = Jet::constant(0.0);
    let mut n1 = Jet::constant(0.0);
    let mut n2 = Jet::constant(0.0);
    for k in 0..4 {
        n0 = n0 + c[k] * win.w0[k];
        n1 = n1 + c[k] * win.w1[k];
        n2 = n2 + c[k] * win.w2[k];
    }
    (n0, n1, n2)
}

impl BicycleProblem {
    fn var(&self, block: usize, i: usize) -> usize {
        block * self.n + i
    }
    fn coef(&self, k: usize) -> usize {
        BLOCKS * self.n + k
    }
    fn next(&self, i: usize) -> usize {
        (i + 1) % self.n
    }
    fn prev(&self, i: usize) -> usize {
        (i + self.n - 1) % self.n
    }
    fn num_rows(&self) -> usize {
        ROW_KINDS * self.n + 1
    }

    fn build_terms(&mut self) {
        let n = self.n;
        let mut terms = Vec::new();
        for i in 0..n {
            let (j, p) = (self.next(i), self.prev(i));
            let v = |b: usize, k: usize| self.var(b, k);
            let node_c = self.node_win[i].idx.map(|k| self.coef(k));
            let mid_c = self.mid_win[i].idx.map(|k| self.coef(k));
            let dyn6 = [v(B_U, i), v(B_VY, i), v(B_R, i), v(B_DL, i), v(B_FXF, i), v(B_FXR, i)];
            let with = |first: usize, rest: &[usize]| {
                let mut a = vec![first];
                a.extend_from_slice(rest);
                a
            };
            let mut add = |kind: Kind, vars: Vec<usize>| {
                let row = match kind {
                    Kind::Budget => Some(ROW_KINDS * n),
                    Kind::Time => None,
                    k => Some(k as usize * n + i),
                };
                let mut arr = [0usize; K];
                arr[..vars.len()].copy_from_slice(&vars);
                terms.push(Term { kind, i, row, vars: arr, nv: vars.len() });
            };
            add(Kind::UDot, with(v(B_UD, i), &dyn6));
            add(Kind::VyDot, with(v(B_VYD, i), &dyn6));
            add(Kind::RDot, with(v(B_RD, i), &dyn6));
            add(Kind::Inv, vec![v(B_INV, i), v(B_N, i), v(B_U, i), v(B_VY, i), v(B_XI, p), v(B_XI, i)]);
            for (kind, s, d) in [
                (Kind::DefU, B_U, B_UD),
                (Kind::DefVy, B_VY, B_VYD),
                (Kind::DefR, B_R, B_RD),
                (Kind::DefDl, B_DL, B_DDL),
            ] {
                add(kind, vec![v(s, i), v(s, j), v(d, i), v(d, j), v(B_INV, i), v(B_INV, j)]);
            }
            add(Kind::Heading, vec![v(B_XI, i), v(B_XI, p), v(B_R, i), v(B_INV, i)]);
            add(Kind::XiDef, vec![v(B_XI, i), v(B_TH, i), v(B_U, i), v(B_U, j), v(B_VY, i), v(B_VY, j)]);
            add(Kind::ThDef, with(v(B_TH, i), &mid_c));
            add(Kind::EllFront, dyn6.to_vec());
            add(Kind::EllRear, dyn6.to_vec());
            add(Kind::NfPos, vec![v(B_U, i), v(B_FXF, i), v(B_FXR, i)]);
            add(Kind::NrPos, vec![v(B_U, i), v(B_FXF, i), v(B_FXR, i)]);
            add(Kind::Power, vec![v(B_FXF, i), v(B_FXR, i), v(B_U, i), v(B_PK, i)]);
            add(Kind::Tie, with(v(B_N, i), &node_c));
            add(Kind::Budget, vec![v(B_INV, i), v(B_PK, i)]);
            add(Kind::Time, vec![v(B_INV, i)]);
        }
        self.terms = terms;
    }

    fn build_hessian_pattern(&mut self) {
        let mut set = BTreeSet::new();
        for t in &self.terms {
            for p in 0..t.nv {
                for q in 0..=p {
                    let (a, b) = (t.vars[p], t.vars[q]);
                    set.insert((a.max(b), a.min(b)));
                }
            }
        }
        self.hess_pairs = set.into_iter().collect();
        let index: HashMap<(usize, usize), usize> =
            self.hess_pairs.iter().enumerate().map(|(k, &pair)| (pair, k)).collect();
        let mut pos = Vec::new();
        for t in &self.terms {
            for p in 0..t.nv {
                for q in 0..=p {
                    let (a, b) = (t.vars[p], t.vars[q]);
                    pos.push(index[&(a.max(b), a.min(b))]);
                }
            }
        }
        self.hess_pos = pos;
    }

    /// Axle loads (front, rear), per unit mass, at surge `u` and net drive force.
    fn loads(&self, i: usize, u: Jet, fxf: Jet, fxr: Jet) -> (Jet, Jet) {
        let uu = u * u;
        let ax_net = fxf + fxr - uu * self.c_d[i];
        let transfer = ax_net * (self.h / self.l);
        let aero = uu * self.c_l;
        let nf = (aero * self.phi + self.nf0) - transfer;
        let nr = (aero * (1.0 - self.phi) + self.nr0) + transfer;
        (nf, nr)
    }

    fn tyre(&self, i: usize, u: Jet, vy: Jet, r: Jet, dl: Jet, fxf: Jet, fxr: Jet) -> Tyre {
        let (nf, nr) = self.loads(i, u, fxf, fxr);
        let pyf = (nf - self.nf0).from_const_minus_scaled(self.mu0, self.k) * nf;
        let pyr = (nr - self.nr0).from_const_minus_scaled(self.mu0, self.k) * nr;
        let alpha_f = dl - ((vy + r * self.a_f) / u).atan();
        let alpha_r = -((vy - r * self.b_r) / u).atan();
        let fyf = pyf * ((alpha_f * self.tyre_b).atan() * self.tyre_c).sin();
        let fyr = pyr * ((alpha_r * self.tyre_b).atan() * self.tyre_c).sin();
        Tyre { nf, nr, pyf, pyr, fyf, fyr }
    }

    fn term_jet(&self, t: &Term, x: &[f64]) -> Jet {
        let w = |k: usize| Jet::var(x[t.vars[k]], k);
        let (ds, i) = (self.ds, t.i);
        let c_d = self.c_d[i];
        match t.kind {
            Kind::UDot | Kind::VyDot | Kind::RDot => {
                let acc = w(0);
                let (u, vy, r, dl, fxf, fxr) = (w(1), w(2), w(3), w(4), w(5), w(6));
                let ty = self.tyre(i, u, vy, r, dl, fxf, fxr);
                let fy_body = ty.fyf * dl.cos() + fxf * dl.sin();
                match t.kind {
                    Kind::UDot => {
                        let fx_body = fxf * dl.cos() - ty.fyf * dl.sin();
                        acc - (r * vy + fx_body + fxr - u * u * c_d)
                    }
                    Kind::VyDot => acc - (-(r * u) + fy_body + ty.fyr),
                    _ => acc - (fy_body * self.a_f - ty.fyr * self.b_r) * (1.0 / self.iz_m),
                }
            }
            Kind::Inv => {
                let (inv, nn, u, vy, xi_p, xi) = (w(0), w(1), w(2), w(3), w(4), w(5));
                let xn = (xi_p + xi) * 0.5;
                inv * (u * xn.cos() - vy * xn.sin()) - (nn * -self.kappa[i] + 1.0)
            }
            Kind::DefU | Kind::DefVy | Kind::DefR | Kind::DefDl => {
                let (si, sj, di, dj, invi, invj) = (w(0), w(1), w(2), w(3), w(4), w(5));
                sj - si - (di * invi + dj * invj) * (0.5 * ds)
            }
            Kind::Heading => {
                let (xi, xi_p, r, inv) = (w(0), w(1), w(2), w(3));
                xi - xi_p - (r * inv - self.kappa[i]) * ds
            }
            Kind::XiDef => {
                let (xi, th, ui, uj, vyi, vyj) = (w(0), w(1), w(2), w(3), w(4), w(5));
                let um = (ui + uj) * 0.5;
                let vm = (vyi + vyj) * 0.5;
                xi - th + (vm / um).atan()
            }
            Kind::ThDef => {
                let th = w(0);
                let (n0, n1, _) = offset(&self.mid_win[i], [w(1), w(2), w(3), w(4)]);
                let k_mid = 0.5 * (self.kappa[i] + self.kappa[self.next(i)]);
                let hm = n0 * -k_mid + 1.0;
                th - (n1 / hm).atan()
            }
            Kind::EllFront | Kind::EllRear => {
                let (u, vy, r, dl, fxf, fxr) = (w(0), w(1), w(2), w(3), w(4), w(5));
                let ty = self.tyre(i, u, vy, r, dl, fxf, fxr);
                let (fx, fy, py) = if t.kind == Kind::EllFront {
                    (fxf, ty.fyf, ty.pyf)
                } else {
                    (fxr, ty.fyr, ty.pyr)
                };
                let a = fx * (py * self.ratio).recip();
                let b = fy * py.recip();
                a * a + b * b
            }
            Kind::NfPos => self.loads(i, w(0), w(1), w(2)).0,
            Kind::NrPos => self.loads(i, w(0), w(1), w(2)).1,
            Kind::Power => {
                let (fxf, fxr, u, pk) = (w(0), w(1), w(2), w(3));
                let drive = if self.awd { (fxf + fxr) * u } else { fxr * u };
                drive - pk - self.p_ice
            }
            Kind::Tie => {
                let nn = w(0);
                let (n0, _, _) = offset(&self.node_win[i], [w(1), w(2), w(3), w(4)]);
                nn - n0
            }
            Kind::Budget => w(0) * w(1) * ds,
            Kind::Time => w(0) * ds,
        }
    }

    fn with_jets<R>(&self, x: &[f64], f: impl FnOnce(&[Jet]) -> R) -> R {
        let mut cache = self.cache.borrow_mut();
        let fresh = matches!(&*cache, Some((cx, _)) if cx.as_slice() == x);
        if !fresh {
            let jets: Vec<Jet> = self.terms.iter().map(|t| self.term_jet(t, x)).collect();
            *cache = Some((x.to_vec(), jets));
        }
        f(&cache.as_ref().unwrap().1)
    }
}

impl Jet {
    /// c - k*self, the load-sensitive grip coefficient mu0 - k*(N - N_static).
    fn from_const_minus_scaled(self, c: f64, k: f64) -> Jet {
        (self * -k) + c
    }
}

impl BasicProblem for BicycleProblem {
    fn num_variables(&self) -> usize {
        BLOCKS * self.n + self.m
    }

    fn bounds(&self, x_l: &mut [Number], x_u: &mut [Number]) -> bool {
        let reach = self.n_left.iter().chain(self.n_right.iter()).fold(0.0_f64, |a, v| a.max(v.abs())) + 5.0;
        for i in 0..self.n {
            let mut set = |b: usize, lo: f64, hi: f64| {
                x_l[b * self.n + i] = lo;
                x_u[b * self.n + i] = hi;
            };
            set(B_U, 8.0, 120.0);
            set(B_VY, -15.0, 15.0);
            set(B_R, -1.0, 1.0);
            set(B_DL, -0.4, 0.4);
            set(B_DDL, -self.steer_rate, self.steer_rate);
            set(B_FXF, -150.0, if self.awd { 80.0 } else { 0.0 });
            set(B_FXR, -150.0, 80.0);
            set(B_PK, 0.0, self.p_mguk);
            set(B_N, self.n_right[i], self.n_left[i]);
            set(B_INV, 0.003, 0.3);
            set(B_UD, -150.0, 150.0);
            set(B_VYD, -150.0, 150.0);
            set(B_RD, -200.0, 200.0);
            set(B_XI, -1.2, 1.2);
            set(B_TH, -1.2, 1.2);
        }
        for k in 0..self.m {
            x_l[self.coef(k)] = -reach;
            x_u[self.coef(k)] = reach;
        }
        true
    }

    fn initial_point(&self, x: &mut [Number]) -> bool {
        x.copy_from_slice(&self.initial);
        true
    }

    fn objective(&self, x: &[Number], _new_x: bool, obj: &mut Number) -> bool {
        *obj = self.with_jets(x, |jets| {
            self.terms.iter().zip(jets).filter(|(t, _)| t.row.is_none()).map(|(_, j)| j.v).sum()
        });
        true
    }

    fn objective_grad(&self, x: &[Number], _new_x: bool, grad_f: &mut [Number]) -> bool {
        grad_f.fill(0.0);
        self.with_jets(x, |jets| {
            for (t, j) in self.terms.iter().zip(jets).filter(|(t, _)| t.row.is_none()) {
                for p in 0..t.nv {
                    grad_f[t.vars[p]] += j.g[p];
                }
            }
        });
        true
    }
}

impl ConstrainedProblem for BicycleProblem {
    fn num_constraints(&self) -> usize {
        self.num_rows()
    }

    fn num_constraint_jacobian_non_zeros(&self) -> usize {
        self.terms.iter().filter(|t| t.row.is_some()).map(|t| t.nv).sum()
    }

    fn constraint_bounds(&self, g_l: &mut [Number], g_u: &mut [Number]) -> bool {
        let n = self.n;
        for r in 0..ROW_KINDS * n {
            let kind = r / n;
            let (lo, hi) = match kind {
                k if k == Kind::EllFront as usize || k == Kind::EllRear as usize => (-1e20, 1.0),
                k if k == Kind::NfPos as usize || k == Kind::NrPos as usize => (0.5, 1e20),
                k if k == Kind::Power as usize => (-1e20, 0.0),
                _ => (0.0, 0.0),
            };
            g_l[r] = lo;
            g_u[r] = hi;
        }
        g_l[ROW_KINDS * n] = -1e20;
        g_u[ROW_KINDS * n] = self.ers_budget;
        true
    }

    fn constraint(&self, x: &[Number], _new_x: bool, g: &mut [Number]) -> bool {
        g.fill(0.0);
        self.with_jets(x, |jets| {
            for (t, j) in self.terms.iter().zip(jets) {
                if let Some(r) = t.row {
                    g[r] += j.v;
                }
            }
        });
        true
    }

    fn constraint_jacobian_indices(&self, irow: &mut [Index], jcol: &mut [Index]) -> bool {
        let mut k = 0;
        for t in self.terms.iter().filter(|t| t.row.is_some()) {
            for p in 0..t.nv {
                irow[k] = t.row.unwrap() as Index;
                jcol[k] = t.vars[p] as Index;
                k += 1;
            }
        }
        true
    }

    fn constraint_jacobian_values(&self, x: &[Number], _new_x: bool, vals: &mut [Number]) -> bool {
        let mut k = 0;
        self.with_jets(x, |jets| {
            for (t, j) in self.terms.iter().zip(jets).filter(|(t, _)| t.row.is_some()) {
                for p in 0..t.nv {
                    vals[k] = j.g[p];
                    k += 1;
                }
            }
        });
        true
    }

    fn num_hessian_non_zeros(&self) -> usize {
        self.hess_pairs.len()
    }

    fn hessian_indices(&self, irow: &mut [Index], jcol: &mut [Index]) -> bool {
        for (k, &(r, c)) in self.hess_pairs.iter().enumerate() {
            irow[k] = r as Index;
            jcol[k] = c as Index;
        }
        true
    }

    fn hessian_values(
        &self,
        x: &[Number],
        _new_x: bool,
        obj_factor: Number,
        lambda: &[Number],
        vals: &mut [Number],
    ) -> bool {
        vals.fill(0.0);
        self.with_jets(x, |jets| {
            let mut at = 0;
            for (t, j) in self.terms.iter().zip(jets) {
                let weight = t.row.map_or(obj_factor, |r| lambda[r]);
                if weight == 0.0 {
                    at += t.nv * (t.nv + 1) / 2;
                    continue;
                }
                for p in 0..t.nv {
                    for q in 0..=p {
                        vals[self.hess_pos[at]] += weight * j.h[p][q];
                        at += 1;
                    }
                }
            }
        });
        true
    }
}

impl BicycleProblem {
    fn new(
        cfg: &BicycleConfig,
        inputs: &SolveInputs,
        kappa: Vec<f64>,
        c_d: Vec<f64>,
        ds: f64,
        n_left: Vec<f64>,
        n_right: Vec<f64>,
        v0: &[f64],
    ) -> BicycleProblem {
        let n = kappa.len();
        let veh = &cfg.vehicle;
        let l = veh.wheelbase;
        let (b_r, a_f) = (veh.front_weight * l, (1.0 - veh.front_weight) * l);
        let (nf0, nr0) = veh.static_loads();
        let params = inputs.params;
        let m = ((n as f64 * ds / cfg.knot_spacing).round() as usize).max(8);
        let budget = inputs.ers_budget.unwrap_or(f64::INFINITY);
        let mut p = BicycleProblem {
            a_f,
            b_r,
            l,
            iz_m: cfg.iz / MASS_KG,
            h: veh.cg_height,
            phi: veh.aero_front,
            mu0: veh.mu0,
            k: veh.k_axle,
            ratio: veh.mu_lon_ratio,
            c_l: veh.lift_coefficient(params.c_d),
            nf0,
            nr0,
            tyre_b: cfg.tyre_b,
            tyre_c: cfg.tyre_c,
            awd: cfg.awd,
            steer_rate: cfg.steer_rate,
            p_ice: params.p_ice,
            p_mguk: params.p_mguk,
            kappa,
            c_d,
            ds,
            n,
            m,
            ers_budget: budget,
            n_left,
            n_right,
            node_win: windows_at(n, ds, m, 0.0),
            mid_win: windows_at(n, ds, m, 0.5),
            initial: Vec::new(),
            terms: Vec::new(),
            hess_pairs: Vec::new(),
            hess_pos: Vec::new(),
            cache: RefCell::new(None),
        };
        p.build_terms();
        p.build_hessian_pattern();
        p.initial = p.warm_start(v0, initial_deployment(v0, ds, budget, params.p_mguk));
        p
    }

    /// The fixed-line point-mass solution laid on the reference line with a kinematic steer
    /// angle; the auxiliaries are then set to be exactly consistent with it.
    fn warm_start(&self, v0: &[f64], pk0: f64) -> Vec<f64> {
        let n = self.n;
        let mut x = vec![0.0; BLOCKS * n + self.m];
        for i in 0..n {
            let j = self.next(i);
            let u = v0[i].clamp(8.0, 120.0);
            let ax = 0.5 * (v0[j] * v0[j] - v0[i] * v0[i]) / self.ds;
            let fx_tot = ax + self.c_d[i] * v0[i] * v0[i];
            let (fxr, fxf) = if fx_tot > 0.0 { (fx_tot, 0.0) } else { (0.6 * fx_tot, 0.4 * fx_tot) };
            x[self.var(B_U, i)] = u;
            x[self.var(B_R, i)] = (v0[i] * self.kappa[i]).clamp(-1.0, 1.0);
            x[self.var(B_DL, i)] = (self.l * self.kappa[i]).clamp(-0.4, 0.4);
            x[self.var(B_FXF, i)] = fxf.clamp(-150.0, if self.awd { 80.0 } else { 0.0 });
            x[self.var(B_FXR, i)] = fxr.clamp(-150.0, 80.0);
            x[self.var(B_PK, i)] = pk0;
            x[self.var(B_INV, i)] = 1.0 / u;
        }
        // accelerations consistent with that state: the defining row at acc = 0 is -f(state)
        for (kind, block) in [(Kind::UDot, B_UD), (Kind::VyDot, B_VYD), (Kind::RDot, B_RD)] {
            for t in self.terms.iter().filter(|t| t.kind == kind) {
                x[self.var(block, t.i)] = -self.term_jet(t, &x).v;
            }
        }
        x
    }
}

/// Minimum-time lap of the single-track model with the offset as a B-spline. Same inputs as
/// solve_racing_line_spline; warm-started from the fixed-line point-mass solution.
pub fn solve_bicycle(
    inputs: &SolveInputs,
    bound_s: &[f64],
    n_left_full: &[f64],
    n_right_full: &[f64],
    cfg: &BicycleConfig,
) -> Result<BicycleSolution, String> {
    let (kappa, ds) = coarsen_periodic(inputs.curvature, inputs.full_ds, inputs.spacing);
    let n = kappa.len();
    let target_s: Vec<f64> = (0..n).map(|i| i as f64 * ds).collect();
    let (n_left, n_right) = resample_bounds(bound_s, n_left_full, n_right_full, &target_s);
    let c_d: Vec<f64> = if inputs.drs_s.is_empty() {
        vec![inputs.params.c_d; n]
    } else {
        resample_drs(inputs.drs_s, inputs.drs_open, &target_s)
            .iter()
            .map(|&open| if open { inputs.params.c_d_drs } else { inputs.params.c_d })
            .collect()
    };
    // Warm start: the fixed-line point mass *without* the steering-rate cap, as in the prototype.
    // The cap is about how fast the point mass may change its path's curvature; this model has
    // its own steer-rate bound, and a cap-slowed warm start sits further from the bicycle's line.
    let warm_inputs = SolveInputs { omega_max: None, ..*inputs };
    let (v0, _, _) = solve_min_time(&warm_inputs)?;
    let problem = BicycleProblem::new(cfg, inputs, kappa.clone(), c_d, ds, n_left, n_right, &v0);
    let post = problem.clone();

    // Two attempts, because neither barrier start is robust alone (measured, Suzuka/Monza/
    // Hungaroring at 10 m and Suzuka at 5 m):
    //  1. mu_init = 1e-3, the setting the point-mass solvers need (a larger one lets the iterates
    //     wander). Takes 25-75 iterations at 10 m, but at 5 m it drives mu to ~1e-7 while still
    //     far from the optimum and then crawls (85.4 s after 1900 iterations; the answer is 84.27).
    //  2. mu_init = 0.1, Ipopt's default. Reaches the right answer at 5 m but fails on some
    //     10 m cases (Monza, Hungaroring) that attempt 1 solves. Its dual residual then creeps
    //     down a flat valley (8e-6 -> 3e-6 over 1500 iterations), so it runs at tol 3e-6: the lap
    //     time is 84.274 s there against ~84.27 at full convergence, and 84.361 s at tol 1e-5.
    // Iteration counts are far above the CasADi prototype's on the harder cases (Monza 10 m:
    // 2078 against 156) although the answers agree to the millisecond.
    let attempts: [(f64, i32, f64); 2] = [(1e-3, 3000, 1e-6), (0.1, 6000, 3e-6)];
    let mut last_err = String::new();
    let mut solved = None;
    for (mu_init, max_iter, tol) in attempts {
        let mut ipopt = Ipopt::new(problem.clone()).unwrap();
        ipopt.set_option("hessian_approximation", "exact");
        ipopt.set_option("mu_strategy", "monotone");
        ipopt.set_option("mu_init", mu_init);
        ipopt.set_option("tol", tol);
        ipopt.set_option("max_iter", max_iter);
        ipopt.set_option("sb", "yes");
        ipopt.set_option("print_level", 5);
        let SolveResult { solver_data: SolverDataMut { solution, .. }, status, .. } = ipopt.solve();
        println!("Ipopt status (mu_init {mu_init}): {:?}", status);
        match check_status(status) {
            Ok(()) => {
                solved = Some(solution.primal_variables.to_vec());
                break;
            }
            Err(e) => last_err = e,
        }
    }
    let x = solved.ok_or(last_err)?;
    let col = |b: usize| x[b * n..(b + 1) * n].to_vec();
    let (u, vy, r, dl, ddl, fxf, fxr, pk, nn, inv) =
        (col(B_U), col(B_VY), col(B_R), col(B_DL), col(B_DDL), col(B_FXF), col(B_FXR), col(B_PK), col(B_N), col(B_INV));

    let c = Jet::constant;
    let (mut alpha_f, mut alpha_r, mut fy_f, mut fy_r, mut nf, mut nr) =
        (vec![], vec![], vec![], vec![], vec![], vec![]);
    for i in 0..n {
        let ty = post.tyre(i, c(u[i]), c(vy[i]), c(r[i]), c(dl[i]), c(fxf[i]), c(fxr[i]));
        alpha_f.push(dl[i] - ((vy[i] + post.a_f * r[i]) / u[i]).atan());
        alpha_r.push(-((vy[i] - post.b_r * r[i]) / u[i]).atan());
        fy_f.push(ty.fyf.v);
        fy_r.push(ty.fyr.v);
        nf.push(ty.nf.v);
        nr.push(ty.nr.v);
    }
    Ok(BicycleSolution {
        lap_time: ds * inv.iter().sum::<f64>(),
        ds,
        velocity: (0..n).map(|i| u[i].hypot(vy[i])).collect(),
        n_profile: nn,
        u,
        vy,
        yaw_rate: r,
        steer: dl,
        steer_rate: ddl,
        alpha_front: alpha_f,
        alpha_rear: alpha_r,
        fx_front: fxf,
        fx_rear: fxr,
        fy_front: fy_f,
        fy_rear: fy_r,
        load_front: nf,
        load_rear: nr,
        p_k: pk,
    })
}

#[cfg(test)]
mod derivative_tests {
    //! Assembled gradient, Jacobian and Hessian against central finite differences of the
    //! values, at a point away from every symmetry; plus agreement with vehicle.rs on loads.
    use super::*;
    use crate::solver::CarParams;

    const N: usize = 24;

    fn lcg(state: &mut u64, lo: f64, hi: f64) -> f64 {
        *state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        lo + (hi - lo) * ((*state >> 11) as f64 / (1u64 << 53) as f64)
    }

    fn car() -> CarParams {
        CarParams {
            mu_lat: 1.6,
            mu_lon: 1.55,
            c_l: 0.006,
            c_d: 0.0015,
            c_d_drs: 0.0013,
            p_ice: 625_000.0 / MASS_KG,
            p_mguk: 120_000.0 / MASS_KG,
        }
    }

    pub(super) fn problem(awd: bool) -> (BicycleProblem, Vec<f64>, Vec<f64>) {
        let params = car();
        let ds = 5.0;
        let kappa: Vec<f64> = (0..N)
            .map(|i| 0.012 * (2.0 * std::f64::consts::PI * 2.0 * i as f64 / N as f64).sin() + 0.004)
            .collect();
        let c_d: Vec<f64> = (0..N).map(|i| if i % 3 == 0 { params.c_d_drs } else { params.c_d }).collect();
        let curv_full = vec![0.01; 10];
        let inputs = SolveInputs {
            curvature: &curv_full,
            full_ds: 1.0,
            params: &params,
            spacing: 5.0,
            drs_s: &[],
            drs_open: &[],
            omega_max: None,
            ers_budget: Some(5000.0),
        };
        let cfg = BicycleConfig { awd, knot_spacing: 15.0, ..BicycleConfig::default() };
        let v0 = vec![50.0; N];
        let mut p = BicycleProblem::new(&cfg, &inputs, kappa, c_d, ds, vec![3.0; N], vec![-3.0; N], &v0);
        // a tight ERS budget so the budget row is not trivially inactive in the Hessian
        p.ers_budget = 5000.0;
        let mut st = 5u64;
        let nv = p.num_variables();
        let mut x = vec![0.0; nv];
        let bounds = |b: usize| -> (f64, f64) {
            match b {
                B_U => (35.0, 80.0),
                B_VY => (-3.0, 3.0),
                B_R => (-0.3, 0.3),
                B_DL => (-0.1, 0.1),
                B_DDL => (-0.5, 0.5),
                B_FXF => (-8.0, 0.0),
                B_FXR => (-8.0, 8.0),
                B_PK => (5.0, 150.0),
                B_N => (-2.0, 2.0),
                B_INV => (0.01, 0.03),
                B_UD | B_VYD => (-5.0, 5.0),
                B_RD => (-2.0, 2.0),
                _ => (-0.15, 0.15), // xi, theta
            }
        };
        for b in 0..BLOCKS {
            let (lo, hi) = bounds(b);
            for i in 0..N {
                x[b * N + i] = lcg(&mut st, lo, hi);
            }
        }
        for k in 0..p.m {
            x[BLOCKS * N + k] = lcg(&mut st, -2.0, 2.0);
        }
        let lambda: Vec<f64> = (0..p.num_rows()).map(|_| lcg(&mut st, 0.2, 1.5)).collect();
        (p, x, lambda)
    }

    fn worst(a: f64, b: f64) -> f64 {
        (a - b).abs() / (1.0 + a.abs().max(b.abs()))
    }

    fn jacobian_dense(p: &BicycleProblem, x: &[f64]) -> Vec<Vec<f64>> {
        let nnz = p.num_constraint_jacobian_non_zeros();
        let (mut ir, mut jc) = (vec![0; nnz], vec![0; nnz]);
        p.constraint_jacobian_indices(&mut ir, &mut jc);
        let mut v = vec![0.0; nnz];
        p.constraint_jacobian_values(x, true, &mut v);
        let mut d = vec![vec![0.0; p.num_variables()]; p.num_constraints()];
        for k in 0..nnz {
            d[ir[k] as usize][jc[k] as usize] += v[k];
        }
        d
    }

    fn lagrangian_gradient(p: &BicycleProblem, x: &[f64], obj: f64, lambda: &[f64]) -> Vec<f64> {
        let mut g = vec![0.0; p.num_variables()];
        p.objective_grad(x, true, &mut g);
        let mut out: Vec<f64> = g.iter().map(|v| obj * v).collect();
        for (row, lam) in jacobian_dense(p, x).iter().zip(lambda) {
            for (o, r) in out.iter_mut().zip(row) {
                *o += lam * r;
            }
        }
        out
    }

    #[test]
    fn jacobian_and_objective_gradient_match_finite_differences() {
        for awd in [false, true] {
            let (p, x, _) = problem(awd);
            let (nv, m) = (p.num_variables(), p.num_constraints());
            let eps = 1e-6;
            let jac = jacobian_dense(&p, &x);
            let mut grad = vec![0.0; nv];
            p.objective_grad(&x, true, &mut grad);
            let (mut wj, mut wg) = (0.0_f64, 0.0_f64);
            for c in 0..nv {
                let (mut xp, mut xm) = (x.clone(), x.clone());
                xp[c] += eps;
                xm[c] -= eps;
                let (mut gp, mut gm) = (vec![0.0; m], vec![0.0; m]);
                p.constraint(&xp, true, &mut gp);
                p.constraint(&xm, true, &mut gm);
                for r in 0..m {
                    wj = wj.max(worst(jac[r][c], (gp[r] - gm[r]) / (2.0 * eps)));
                }
                let (mut fp, mut fm) = (0.0, 0.0);
                p.objective(&xp, true, &mut fp);
                p.objective(&xm, true, &mut fm);
                wg = wg.max(worst(grad[c], (fp - fm) / (2.0 * eps)));
            }
            assert!(wj < 1e-5, "awd={awd}: Jacobian off by {wj:.3e}");
            assert!(wg < 1e-6, "awd={awd}: objective gradient off by {wg:.3e}");
        }
    }

    #[test]
    fn hessian_matches_finite_differences_everywhere() {
        let (p, x, lambda) = problem(true);
        let (obj, eps, nv) = (0.7, 1e-5, p.num_variables());
        let nnz = p.num_hessian_non_zeros();
        let (mut ir, mut jc) = (vec![0; nnz], vec![0; nnz]);
        p.hessian_indices(&mut ir, &mut jc);
        let mut v = vec![0.0; nnz];
        p.hessian_values(&x, true, obj, &lambda, &mut v);
        let mut analytic = vec![vec![0.0; nv]; nv];
        for k in 0..nnz {
            let (r, c) = (ir[k] as usize, jc[k] as usize);
            assert!(r >= c);
            analytic[r][c] += v[k];
            if r != c {
                analytic[c][r] += v[k];
            }
        }
        let (mut worst_h, mut at) = (0.0_f64, (0, 0));
        for c in 0..nv {
            let (mut xp, mut xm) = (x.clone(), x.clone());
            xp[c] += eps;
            xm[c] -= eps;
            let gp = lagrangian_gradient(&p, &xp, obj, &lambda);
            let gm = lagrangian_gradient(&p, &xm, obj, &lambda);
            for r in 0..nv {
                let err = worst(analytic[r][c], (gp[r] - gm[r]) / (2.0 * eps));
                if err > worst_h {
                    worst_h = err;
                    at = (r, c);
                }
            }
        }
        assert!(worst_h < 1e-4, "Hessian off by {worst_h:.3e} at {at:?} (block {} of {BLOCKS})", at.0 / N);
    }

    /// The axle loads and lateral capacities the solver uses are vehicle.rs's, not a copy that
    /// can drift: same inputs through both must agree.
    #[test]
    fn loads_and_capacity_agree_with_vehicle_rs() {
        let (p, _, _) = problem(false);
        let veh = VehicleParams::f1_2018();
        let c_d = p.c_d[0];
        let (u, fxf, fxr) = (63.0, -3.0, 5.5);
        let (nf, nr) = p.loads(0, Jet::constant(u), Jet::constant(fxf), Jet::constant(fxr));
        let a_x = fxf + fxr - c_d * u * u;
        let (vf, vr) = veh.axle_loads(u, a_x, p.c_l);
        assert!((nf.v - vf).abs() < 1e-9 && (nr.v - vr).abs() < 1e-9, "loads {} {} vs {vf} {vr}", nf.v, nr.v);
        let ty = p.tyre(0, Jet::constant(u), Jet::constant(0.0), Jet::constant(0.0), Jet::constant(0.0),
                        Jet::constant(fxf), Jet::constant(fxr));
        let (nf0, nr0) = veh.static_loads();
        assert!((ty.pyf.v - veh.axle_lateral_capacity(vf, nf0)).abs() < 1e-9);
        assert!((ty.pyr.v - veh.axle_lateral_capacity(vr, nr0)).abs() < 1e-9);
    }
}
