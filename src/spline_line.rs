// Racing-line solver with the lateral offset as a periodic cubic B-spline (port of
// python_scripts/proto_bicycle.py::solve_pm_free_spline).
//
// optimal.rs's RacingLineProblem carries one free offset per node and recovers heading and
// curvature from finite differences of it. A wiggle with a 2.5-4 cell wavelength then has
// a curvature the solver underreports by ~2x, and the line gains time from it even in a
// +-1 cm corridor (the "weave", DISCUSSION.md V13; the prototype's midpoint test showed
// the cause is this geometry, not where the friction ellipse is enforced).
//
// Here n(s) = sum_k c_k B_k(s) with knots every `knot_spacing` metres, so n, n' and n'' are
// exact, and with h = 1 - n*kappa_ref:
//   tan(xi) = n'/h,   q = sqrt(h^2 + n'^2)   (path length per metre of reference line),
//   xi'     = (h*n'' - n'*h') / (h^2 + n'^2),  h' = -n'*kappa_ref - n*kappa_ref',
//   kappa   = (kappa_ref + xi') / q.
// No heading variable and no heading/offset defect equations remain.
//
// Variables: x = v^2, u = a_lon, p_k per node, plus q and kappa per node (defined by one
// equality each, local to a node's 4 spline coefficients) and the M coefficients.
//   rows: x-defect, ellipse, power, steering rate, q-definition, kappa-definition,
//         corridor (n_right <= n <= n_left), and the lap's energy budget.
//
// Derivatives: every row is a small function of at most 7 variables, written once over a
// second-order forward-mode `Jet`, so value, Jacobian row and Hessian block come from the
// same code and cannot disagree. The tests compare the assembled matrices with finite
// differences.

use std::collections::{BTreeSet, HashMap};
use std::ops::{Add, Div, Mul, Neg, Sub};

use ipopt::*;

use crate::optimal::{
    check_status, coarsen_periodic, initial_deployment, resample_bounds, resample_drs,
    RacingLineSolution, SolveInputs,
};
use crate::solver::{backward_pass, corner_speed_limits, forward_pass, top_speed_drs, CarParams};
use crate::track::{bspline_basis, bspline_basis_d1, bspline_basis_d2};

const G: f64 = 9.81;
const K: usize = 7; // most variables any one row touches

// ---------------------------------------------------------------------------------------
// Second-order forward-mode automatic differentiation over up to K local variables.
// ---------------------------------------------------------------------------------------

#[derive(Clone, Copy)]
struct Jet {
    v: f64,
    g: [f64; K],
    h: [[f64; K]; K],
}

impl Jet {
    fn constant(v: f64) -> Jet {
        Jet { v, g: [0.0; K], h: [[0.0; K]; K] }
    }

    fn var(v: f64, idx: usize) -> Jet {
        let mut j = Jet::constant(v);
        j.g[idx] = 1.0;
        j
    }

    /// f(self) given f, f' and f'' evaluated at self.v.
    fn compose(self, f0: f64, f1: f64, f2: f64) -> Jet {
        let mut out = Jet::constant(f0);
        for p in 0..K {
            out.g[p] = f1 * self.g[p];
            for q in 0..K {
                out.h[p][q] = f1 * self.h[p][q] + f2 * self.g[p] * self.g[q];
            }
        }
        out
    }

    fn sqrt(self) -> Jet {
        let s = self.v.sqrt();
        self.compose(s, 0.5 / s, -0.25 / (s * self.v))
    }

    fn recip(self) -> Jet {
        let r = 1.0 / self.v;
        self.compose(r, -r * r, 2.0 * r * r * r)
    }
}

impl Add for Jet {
    type Output = Jet;
    fn add(self, o: Jet) -> Jet {
        let mut r = self;
        r.v += o.v;
        for p in 0..K {
            r.g[p] += o.g[p];
            for q in 0..K {
                r.h[p][q] += o.h[p][q];
            }
        }
        r
    }
}

impl Sub for Jet {
    type Output = Jet;
    fn sub(self, o: Jet) -> Jet {
        self + (-o)
    }
}

impl Neg for Jet {
    type Output = Jet;
    fn neg(self) -> Jet {
        self * -1.0
    }
}

impl Mul for Jet {
    type Output = Jet;
    fn mul(self, o: Jet) -> Jet {
        let mut r = Jet::constant(self.v * o.v);
        for p in 0..K {
            r.g[p] = self.g[p] * o.v + self.v * o.g[p];
            for q in 0..K {
                r.h[p][q] = self.h[p][q] * o.v
                    + o.h[p][q] * self.v
                    + self.g[p] * o.g[q]
                    + self.g[q] * o.g[p];
            }
        }
        r
    }
}

impl Mul<f64> for Jet {
    type Output = Jet;
    fn mul(self, c: f64) -> Jet {
        let mut r = self;
        r.v *= c;
        for p in 0..K {
            r.g[p] *= c;
            for q in 0..K {
                r.h[p][q] *= c;
            }
        }
        r
    }
}

impl Add<f64> for Jet {
    type Output = Jet;
    fn add(self, c: f64) -> Jet {
        let mut r = self;
        r.v += c;
        r
    }
}

impl Sub<f64> for Jet {
    type Output = Jet;
    fn sub(self, c: f64) -> Jet {
        self + (-c)
    }
}

impl Div for Jet {
    type Output = Jet;
    fn div(self, o: Jet) -> Jet {
        self * o.recip()
    }
}

// ---------------------------------------------------------------------------------------
// The problem
// ---------------------------------------------------------------------------------------

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Kind {
    XDefect,  // vars x_i, x_j, u_i, u_j, q_i, q_j
    Ellipse,  // x_i, u_i, kappa_i
    Power,    // x_i, u_i, pk_i
    Rate,     // x_i, kappa_i, kappa_j
    QDef,     // q_i, c0..c3
    KappaDef, // kappa_i, q_i, c0..c3
    Corridor, // c0..c3
    Budget,   // x_i, pk_i, q_i        (one term per node, all in the last row)
    Time,     // x_i, q_i              (one term per node, the objective)
}

#[derive(Clone)]
struct Term {
    kind: Kind,
    i: usize,
    /// Constraint row, or None for the objective.
    row: Option<usize>,
    vars: [usize; K],
    nv: usize,
}

/// Where node i sits in the spline: its 4 coefficient indices and the weights of n, n', n''.
#[derive(Clone, Copy)]
struct Window {
    idx: [usize; 4],
    w0: [f64; 4],
    w1: [f64; 4],
    w2: [f64; 4],
}

pub(crate) struct SplineProblem {
    curvature: Vec<f64>,
    dcurvature: Vec<f64>, // d kappa_ref / ds, central difference
    params: CarParams,
    c_d: Vec<f64>,
    ds: f64,
    n: usize,
    m: usize, // spline coefficients
    x_min: f64,
    x_max: f64,
    u_bound: f64,
    kappa_bound: f64,
    rate_bound_sq: f64,
    ers_budget: f64,
    initial_pk: f64,
    n_left: Vec<f64>,
    n_right: Vec<f64>,
    initial_x: Vec<f64>,
    initial_u: Vec<f64>,
    windows: Vec<Window>,
    terms: Vec<Term>,
    hess_pairs: Vec<(usize, usize)>,
    hess_pos: Vec<usize>, // per term, per local (p >= q) pair, in term order
}

impl SplineProblem {
    fn next(&self, i: usize) -> usize {
        (i + 1) % self.n
    }

    // variable layout
    fn ix(&self, i: usize) -> usize { i }
    fn iu(&self, i: usize) -> usize { self.n + i }
    fn ip(&self, i: usize) -> usize { 2 * self.n + i }
    fn iq(&self, i: usize) -> usize { 3 * self.n + i }
    fn ik(&self, i: usize) -> usize { 4 * self.n + i }
    fn ic(&self, k: usize) -> usize { 5 * self.n + k }

    fn num_rows(&self) -> usize {
        7 * self.n + 1
    }

    fn build_windows(n: usize, ds: f64, m: usize) -> Vec<Window> {
        let length = n as f64 * ds;
        let h = length / m as f64;
        (0..n)
            .map(|i| {
                let t = i as f64 * ds;
                let seg = ((t / h).floor() as usize).min(m - 1);
                let u = (t / h - seg as f64).clamp(0.0, 1.0);
                let b0 = bspline_basis(u);
                let b1 = bspline_basis_d1(u);
                let b2 = bspline_basis_d2(u);
                let mut w = Window { idx: [0; 4], w0: b0, w1: [0.0; 4], w2: [0.0; 4] };
                for k in 0..4 {
                    w.idx[k] = (seg + k) % m;
                    w.w1[k] = b1[k] / h;
                    w.w2[k] = b2[k] / (h * h);
                }
                w
            })
            .collect()
    }

    fn build_terms(&mut self) {
        let n = self.n;
        let mut terms = Vec::new();
        let mk = |kind, i, row, vs: &[usize]| {
            let mut vars = [0usize; K];
            vars[..vs.len()].copy_from_slice(vs);
            Term { kind, i, row, vars, nv: vs.len() }
        };
        for i in 0..n {
            let j = self.next(i);
            let win = self.windows[i].idx.map(|k| self.ic(k));
            terms.push(mk(Kind::XDefect, i, Some(i),
                &[self.ix(i), self.ix(j), self.iu(i), self.iu(j), self.iq(i), self.iq(j)]));
            terms.push(mk(Kind::Ellipse, i, Some(n + i), &[self.ix(i), self.iu(i), self.ik(i)]));
            terms.push(mk(Kind::Power, i, Some(2 * n + i), &[self.ix(i), self.iu(i), self.ip(i)]));
            terms.push(mk(Kind::Rate, i, Some(3 * n + i), &[self.ix(i), self.ik(i), self.ik(j)]));
            terms.push(mk(Kind::QDef, i, Some(4 * n + i),
                &[self.iq(i), win[0], win[1], win[2], win[3]]));
            terms.push(mk(Kind::KappaDef, i, Some(5 * n + i),
                &[self.ik(i), self.iq(i), win[0], win[1], win[2], win[3]]));
            terms.push(mk(Kind::Corridor, i, Some(6 * n + i), &win));
            terms.push(mk(Kind::Budget, i, Some(7 * n), &[self.ix(i), self.ip(i), self.iq(i)]));
            terms.push(mk(Kind::Time, i, None, &[self.ix(i), self.iq(i)]));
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

    /// n, n', n'' at node i from its four coefficient jets.
    fn offset_jets(&self, i: usize, c: [Jet; 4]) -> (Jet, Jet, Jet) {
        let w = &self.windows[i];
        let mut n0 = Jet::constant(0.0);
        let mut n1 = Jet::constant(0.0);
        let mut n2 = Jet::constant(0.0);
        for k in 0..4 {
            n0 = n0 + c[k] * w.w0[k];
            n1 = n1 + c[k] * w.w1[k];
            n2 = n2 + c[k] * w.w2[k];
        }
        (n0, n1, n2)
    }

    fn term_jet(&self, t: &Term, x: &[f64]) -> Jet {
        let w = |k: usize| Jet::var(x[t.vars[k]], k);
        let (ds, i) = (self.ds, t.i);
        let cw = |first: usize| [w(first), w(first + 1), w(first + 2), w(first + 3)];
        match t.kind {
            Kind::XDefect => {
                let (xi, xj, ui, uj, qi, qj) = (w(0), w(1), w(2), w(3), w(4), w(5));
                (xj - xi) - (qi * ui + qj * uj) * ds
            }
            Kind::Ellipse => {
                let (xx, u, kap) = (w(0), w(1), w(2));
                let g = xx * self.params.c_l + G;
                let lat = (xx * kap) * (g * self.params.mu_lat).recip();
                let lon = (u + xx * self.c_d[i]) * (g * self.params.mu_lon).recip();
                lat * lat + lon * lon
            }
            Kind::Power => {
                let (xx, u, pk) = (w(0), w(1), w(2));
                u - (pk + self.params.p_ice) * xx.sqrt().recip() + xx * self.c_d[i]
            }
            Kind::Rate => {
                let (xx, ki, kj) = (w(0), w(1), w(2));
                let d = kj - ki;
                d * d * xx
            }
            Kind::QDef => {
                let q = w(0);
                let (n0, n1, _) = self.offset_jets(i, cw(1));
                let h = n0 * -self.curvature[i] + 1.0;
                q - (h * h + n1 * n1).sqrt()
            }
            Kind::KappaDef => {
                let (kap, q) = (w(0), w(1));
                let (n0, n1, n2) = self.offset_jets(i, cw(2));
                let h = n0 * -self.curvature[i] + 1.0;
                let dh = n1 * -self.curvature[i] - n0 * self.dcurvature[i];
                let a = h * h + n1 * n1;
                let xi_p = (h * n2 - n1 * dh) / a;
                kap * q - xi_p - self.curvature[i]
            }
            Kind::Corridor => self.offset_jets(i, cw(0)).0,
            Kind::Budget => {
                let (xx, pk, q) = (w(0), w(1), w(2));
                q * pk * xx.sqrt().recip() * ds
            }
            Kind::Time => {
                let (xx, q) = (w(0), w(1));
                q * xx.sqrt().recip() * ds
            }
        }
    }
}

impl BasicProblem for SplineProblem {
    fn num_variables(&self) -> usize {
        5 * self.n + self.m
    }

    fn bounds(&self, x_l: &mut [Number], x_u: &mut [Number]) -> bool {
        let n = self.n;
        let reach = self
            .n_left
            .iter()
            .chain(self.n_right.iter())
            .fold(0.0_f64, |a, v| a.max(v.abs()))
            + 5.0;
        for i in 0..n {
            x_l[self.ix(i)] = self.x_min;
            x_u[self.ix(i)] = self.x_max;
            x_l[self.iu(i)] = -self.u_bound;
            x_u[self.iu(i)] = self.u_bound;
            x_l[self.ip(i)] = 0.0;
            x_u[self.ip(i)] = self.params.p_mguk;
            x_l[self.iq(i)] = 0.5; // domain guard: q = sqrt(h^2 + n'^2) is ~1 on any real line
            x_u[self.iq(i)] = 5.0;
            x_l[self.ik(i)] = -self.kappa_bound;
            x_u[self.ik(i)] = self.kappa_bound;
        }
        for k in 0..self.m {
            x_l[self.ic(k)] = -reach;
            x_u[self.ic(k)] = reach;
        }
        true
    }

    fn initial_point(&self, x: &mut [Number]) -> bool {
        // c = 0 is the reference line: n = n' = 0, q = 1, kappa = kappa_ref -- exactly the
        // fixed-line problem, so the start is feasible for every geometry row.
        let n = self.n;
        for i in 0..n {
            x[self.ix(i)] = self.initial_x[i];
            x[self.iu(i)] = self.initial_u[i];
            x[self.ip(i)] = self.initial_pk;
            x[self.iq(i)] = 1.0;
            x[self.ik(i)] = self.curvature[i];
        }
        for k in 0..self.m {
            x[self.ic(k)] = 0.0;
        }
        true
    }

    fn objective(&self, x: &[Number], _new_x: bool, obj: &mut Number) -> bool {
        *obj = self
            .terms
            .iter()
            .filter(|t| t.row.is_none())
            .map(|t| self.term_jet(t, x).v)
            .sum();
        true
    }

    fn objective_grad(&self, x: &[Number], _new_x: bool, grad_f: &mut [Number]) -> bool {
        grad_f.fill(0.0);
        for t in self.terms.iter().filter(|t| t.row.is_none()) {
            let j = self.term_jet(t, x);
            for p in 0..t.nv {
                grad_f[t.vars[p]] += j.g[p];
            }
        }
        true
    }
}

impl ConstrainedProblem for SplineProblem {
    fn num_constraints(&self) -> usize {
        self.num_rows()
    }

    fn num_constraint_jacobian_non_zeros(&self) -> usize {
        self.terms.iter().filter(|t| t.row.is_some()).map(|t| t.nv).sum()
    }

    fn constraint_bounds(&self, g_l: &mut [Number], g_u: &mut [Number]) -> bool {
        let n = self.n;
        for i in 0..n {
            g_l[i] = 0.0; // x-defect
            g_u[i] = 0.0;
            g_l[n + i] = -1e20; // ellipse <= 1
            g_u[n + i] = 1.0;
            g_l[2 * n + i] = -1e20; // power <= 0
            g_u[2 * n + i] = 0.0;
            g_l[3 * n + i] = -1e20; // steering rate
            g_u[3 * n + i] = self.rate_bound_sq;
            g_l[4 * n + i] = 0.0; // q definition
            g_u[4 * n + i] = 0.0;
            g_l[5 * n + i] = 0.0; // kappa definition
            g_u[5 * n + i] = 0.0;
            g_l[6 * n + i] = self.n_right[i]; // corridor
            g_u[6 * n + i] = self.n_left[i];
        }
        g_l[7 * n] = -1e20;
        g_u[7 * n] = self.ers_budget;
        true
    }

    fn constraint(&self, x: &[Number], _new_x: bool, g: &mut [Number]) -> bool {
        g.fill(0.0);
        for t in self.terms.iter().filter(|t| t.row.is_some()) {
            g[t.row.unwrap()] += self.term_jet(t, x).v;
        }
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
        for t in self.terms.iter().filter(|t| t.row.is_some()) {
            let j = self.term_jet(t, x);
            for p in 0..t.nv {
                vals[k] = j.g[p];
                k += 1;
            }
        }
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
        let mut at = 0;
        for t in &self.terms {
            let weight = match t.row {
                None => obj_factor,
                Some(r) => lambda[r],
            };
            if weight == 0.0 {
                at += t.nv * (t.nv + 1) / 2;
                continue;
            }
            let j = self.term_jet(t, x);
            for p in 0..t.nv {
                for q in 0..=p {
                    vals[self.hess_pos[at]] += weight * j.h[p][q];
                    at += 1;
                }
            }
        }
        true
    }
}

/// Racing-line solve with the offset as a periodic cubic B-spline with knots every
/// `knot_spacing` metres (the repo fits its centreline at 12 m; see the module comment).
/// Same inputs and result type as optimal::solve_racing_line; `xi` is the heading error of
/// the driven line, atan(n'/h).
pub fn solve_racing_line_spline(
    inputs: &SolveInputs,
    bound_s: &[f64],
    n_left_full: &[f64],
    n_right_full: &[f64],
    knot_spacing: f64,
) -> Result<RacingLineSolution, String> {
    let SolveInputs { curvature: curvature_full, full_ds, params, spacing: target_spacing,
                      drs_s, drs_open, omega_max, ers_budget } = *inputs;
    let (curvature, ds) = coarsen_periodic(curvature_full, full_ds, target_spacing);
    let n = curvature.len();
    let target_s: Vec<f64> = (0..n).map(|i| i as f64 * ds).collect();
    let (n_left, n_right) = resample_bounds(bound_s, n_left_full, n_right_full, &target_s);
    let c_d: Vec<f64> = if drs_s.is_empty() {
        vec![params.c_d; n]
    } else {
        resample_drs(drs_s, drs_open, &target_s)
            .iter()
            .map(|&open| if open { params.c_d_drs } else { params.c_d })
            .collect()
    };

    let corner_lims = corner_speed_limits(&curvature, params);
    let v_back = backward_pass(&curvature, &corner_lims, params, ds);
    let v_init = forward_pass(&curvature, &v_back, params, ds);
    let x_min = 5.0 * 5.0;
    let x_max = top_speed_drs(params).powi(2);
    let initial_x: Vec<f64> = v_init.iter().map(|v| v.powi(2).clamp(x_min, x_max)).collect();
    let initial_u: Vec<f64> = (0..n)
        .map(|i| (initial_x[(i + 1) % n] - initial_x[i]) / (2.0 * ds))
        .collect();
    let max_abs_kappa = curvature.iter().cloned().fold(0.0_f64, |acc, k| acc.max(k.abs()));
    let budget = ers_budget.unwrap_or(f64::INFINITY);

    let m = ((n as f64 * ds / knot_spacing).round() as usize).max(8);
    let dcurvature: Vec<f64> = (0..n)
        .map(|i| (curvature[(i + 1) % n] - curvature[(i + n - 1) % n]) / (2.0 * ds))
        .collect();
    let mut problem = SplineProblem {
        curvature: curvature.clone(),
        dcurvature,
        params: params.clone(),
        c_d: c_d.clone(),
        ds,
        n,
        m,
        x_min,
        x_max,
        u_bound: 10.0 * G,
        kappa_bound: 3.0 * max_abs_kappa + 0.05,
        rate_bound_sq: omega_max.map(|w| (w * ds).powi(2)).unwrap_or(1e20),
        ers_budget: budget,
        initial_pk: initial_deployment(&v_init, ds, budget, params.p_mguk),
        n_left,
        n_right,
        initial_x,
        initial_u,
        windows: SplineProblem::build_windows(n, ds, m),
        terms: Vec::new(),
        hess_pairs: Vec::new(),
        hess_pos: Vec::new(),
    };
    problem.build_terms();
    problem.build_hessian_pattern();
    let windows = problem.windows.clone();
    let kref = curvature.clone();

    let mut ipopt = Ipopt::new(problem).unwrap();
    ipopt.set_option("hessian_approximation", "exact");
    // Monotone with a small mu_init for the same reason as optimal.rs: from the warm start the
    // adaptive rule inflates mu and the iterates wander.
    ipopt.set_option("mu_strategy", "monotone");
    ipopt.set_option("mu_init", 1e-3);
    ipopt.set_option("tol", 1e-6);
    ipopt.set_option("max_iter", 3000);
    ipopt.set_option("sb", "yes");
    ipopt.set_option("print_level", 5);

    let SolveResult { solver_data: SolverDataMut { solution, .. }, status, .. } = ipopt.solve();
    println!("Ipopt status: {:?}", status);
    check_status(status)?;

    let sol = solution.primal_variables;
    let v_2: Vec<f64> = sol[0..n].to_vec();
    let velocity: Vec<f64> = v_2.iter().map(|x| x.sqrt()).collect();
    let u: Vec<f64> = sol[n..2 * n].to_vec();
    let p_k: Vec<f64> = sol[2 * n..3 * n].to_vec();
    let q: Vec<f64> = sol[3 * n..4 * n].to_vec();
    let kappa: Vec<f64> = sol[4 * n..5 * n].to_vec();
    let coef = &sol[5 * n..5 * n + m];

    let mut n_profile = Vec::with_capacity(n);
    let mut xi = Vec::with_capacity(n);
    for i in 0..n {
        let w = &windows[i];
        let n0: f64 = (0..4).map(|k| w.w0[k] * coef[w.idx[k]]).sum();
        let n1: f64 = (0..4).map(|k| w.w1[k] * coef[w.idx[k]]).sum();
        n_profile.push(n0);
        xi.push(n1.atan2(1.0 - n0 * kref[i]));
    }

    let mut a_lats = Vec::with_capacity(n);
    let grip_usage: Vec<f64> = (0..n)
        .map(|i| {
            let g_eff = G + params.c_l * v_2[i];
            let a_lat = v_2[i] * kappa[i];
            a_lats.push(a_lat);
            let w = u[i] + c_d[i] * v_2[i];
            ((a_lat / (params.mu_lat * g_eff)).powi(2) + (w / (params.mu_lon * g_eff)).powi(2)).sqrt()
        })
        .collect();
    // Same trapezoid as the objective: ds * sum q_i / v_i.
    let lap_time: f64 = (0..n).map(|i| ds * q[i] / velocity[i]).sum();

    Ok(RacingLineSolution { velocity, n_profile, lap_time, ds, u, xi, kappa, p_k, a_lats, grip_usage })
}

#[cfg(test)]
mod derivative_tests {
    //! The Jet-assembled gradient, Jacobian and Hessian against central finite differences of
    //! the *values*, at a point away from every symmetry. The Jet arithmetic is exercised
    //! through the same code path the solver uses, so this checks the assembly (variable
    //! indices, pattern positions, lambda weighting) as well as the arithmetic.
    use super::*;
    use crate::api::MASS_KG;

    const N: usize = 40;

    fn lcg(state: &mut u64, lo: f64, hi: f64) -> f64 {
        *state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        lo + (hi - lo) * ((*state >> 11) as f64 / (1u64 << 53) as f64)
    }

    fn problem() -> (SplineProblem, Vec<f64>, Vec<f64>) {
        let params = CarParams {
            mu_lat: 1.6,
            mu_lon: 1.55,
            c_l: 0.006,
            c_d: 0.0015,
            c_d_drs: 0.0013,
            p_ice: 625_000.0 / MASS_KG,
            p_mguk: 120_000.0 / MASS_KG,
        };
        let ds = 5.0;
        let mut st = 11u64;
        let curvature: Vec<f64> = (0..N)
            .map(|i| 0.012 * (2.0 * std::f64::consts::PI * i as f64 / N as f64 * 2.0).sin() + 0.004)
            .collect();
        let dcurvature: Vec<f64> = (0..N)
            .map(|i| (curvature[(i + 1) % N] - curvature[(i + N - 1) % N]) / (2.0 * ds))
            .collect();
        let c_d: Vec<f64> = (0..N).map(|i| if i % 3 == 0 { params.c_d_drs } else { params.c_d }).collect();
        let m = 12;
        let mut p = SplineProblem {
            curvature,
            dcurvature,
            params,
            c_d,
            ds,
            n: N,
            m,
            x_min: 25.0,
            x_max: 10_000.0,
            u_bound: 98.0,
            kappa_bound: 0.3,
            rate_bound_sq: 1e20,
            ers_budget: 5000.0,
            initial_pk: 50.0,
            n_left: vec![3.0; N],
            n_right: vec![-3.0; N],
            initial_x: vec![500.0; N],
            initial_u: vec![0.0; N],
            windows: SplineProblem::build_windows(N, ds, m),
            terms: Vec::new(),
            hess_pairs: Vec::new(),
            hess_pos: Vec::new(),
        };
        p.build_terms();
        p.build_hessian_pattern();
        let nv = p.num_variables();
        let mut x = vec![0.0; nv];
        for i in 0..N {
            x[i] = lcg(&mut st, 300.0, 900.0);
            x[N + i] = lcg(&mut st, -5.0, 5.0);
            x[2 * N + i] = lcg(&mut st, 5.0, 150.0);
            x[3 * N + i] = lcg(&mut st, 0.9, 1.3);
            x[4 * N + i] = p.curvature[i] + lcg(&mut st, -0.004, 0.004);
        }
        for k in 0..m {
            x[5 * N + k] = lcg(&mut st, -2.0, 2.0);
        }
        let lambda: Vec<f64> = (0..p.num_rows()).map(|_| lcg(&mut st, 0.2, 1.5)).collect();
        (p, x, lambda)
    }

    fn worst(a: f64, b: f64) -> f64 {
        (a - b).abs() / (1.0 + a.abs().max(b.abs()))
    }

    fn jacobian_dense(p: &SplineProblem, x: &[f64]) -> Vec<Vec<f64>> {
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

    fn lagrangian_gradient(p: &SplineProblem, x: &[f64], obj: f64, lambda: &[f64]) -> Vec<f64> {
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
        let (p, x, _) = problem();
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
        assert!(wj < 1e-6, "Jacobian off by {wj:.3e}");
        assert!(wg < 1e-6, "objective gradient off by {wg:.3e}");
    }

    #[test]
    fn hessian_matches_finite_differences_everywhere() {
        let (p, x, lambda) = problem();
        let (obj, eps, nv) = (0.7, 1e-5, p.num_variables());
        let nnz = p.num_hessian_non_zeros();
        let (mut ir, mut jc) = (vec![0; nnz], vec![0; nnz]);
        p.hessian_indices(&mut ir, &mut jc);
        let mut v = vec![0.0; nnz];
        p.hessian_values(&x, true, obj, &lambda, &mut v);
        let mut analytic = vec![vec![0.0; nv]; nv];
        for k in 0..nnz {
            let (r, c) = (ir[k] as usize, jc[k] as usize);
            assert!(r >= c, "entry ({r},{c}) is above the diagonal");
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
        assert!(worst_h < 1e-5, "Hessian off by {worst_h:.3e} at {at:?}");
    }

    /// c = 0 must be exactly the reference line: q = 1 and kappa = kappa_ref satisfy the
    /// geometry rows, which is what lets the solve start from the fixed-line warm start.
    #[test]
    fn zero_offset_is_the_reference_line() {
        let (p, mut x, _) = problem();
        for k in 0..p.m {
            x[p.ic(k)] = 0.0;
        }
        for i in 0..N {
            x[p.iq(i)] = 1.0;
            x[p.ik(i)] = p.curvature[i];
        }
        let mut g = vec![0.0; p.num_constraints()];
        p.constraint(&x, true, &mut g);
        for i in 0..N {
            assert!(g[4 * N + i].abs() < 1e-12, "q row {i}: {}", g[4 * N + i]);
            assert!(g[5 * N + i].abs() < 1e-12, "kappa row {i}: {}", g[5 * N + i]);
            assert!(g[6 * N + i].abs() < 1e-12);
        }
    }

    /// A constant offset on a circle of curvature k0 has curvature k0/(1 - n*k0): checks
    /// the kappa row against geometry that is known in closed form.
    #[test]
    fn constant_offset_on_a_circle_has_the_closed_form_curvature() {
        let (mut p, mut x, _) = problem();
        let k0 = 0.01;
        p.curvature = vec![k0; N];
        p.dcurvature = vec![0.0; N];
        let off = 1.5;
        for k in 0..p.m {
            x[p.ic(k)] = off; // partition of unity: n = off at every node
        }
        for i in 0..N {
            x[p.iq(i)] = 1.0 - off * k0;
            x[p.ik(i)] = k0 / (1.0 - off * k0);
        }
        let mut g = vec![0.0; p.num_constraints()];
        p.constraint(&x, true, &mut g);
        for i in 0..N {
            assert!(g[4 * N + i].abs() < 1e-12, "q row {i}: {}", g[4 * N + i]);
            assert!(g[5 * N + i].abs() < 1e-12, "kappa row {i}: {}", g[5 * N + i]);
        }
    }
}
