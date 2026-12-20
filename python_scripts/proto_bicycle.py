"""Throwaway prototype: does a dynamic single-track (bicycle) model fix the racing line?

Not part of the solver. The Rust racing-line solver is a point mass, and DISCUSSION.md (V7, V13)
ends with it reading ~6% faster than any real lap, plus a ~1 s "weave" that survives with the
corridor pinned to +-1 cm. Step 0 (check_yaw_demand.py) showed yaw *inertia* is a small claim on
grip, so if a vehicle model helps it is through slip angles and per-axle grip. This script asks
that question cheaply: CasADi differentiates the equations automatically, so there are no
hand-derived Jacobians to get wrong, and it hands the NLP to the same Ipopt the Rust side uses.

Three vehicles, all per unit of car mass like the rest of the repo (so m cancels):

  pm         the repo's point mass: x = v^2, net accel u, one friction ellipse, lumped c_l.
             Re-implemented here so every comparison is made inside ONE framework; its fixed-
             line time should land near the Rust `optimal` time (no DRS, no steering-rate cap).
  structure  the bicycle given the point mass's exact grip (mu 1.6, no load sensitivity, repo's
             lumped c_l, aero balance = weight balance, no load transfer). Differs from `pm`
             ONLY in structure: slip angles, yaw dynamics, two axles. Cannot be faster than pm.
  vehicle    the bicycle with src/vehicle.rs's physics: physical c_l, load transfer, and
             mu(N) = mu0 - k(N - N_static) per axle.

Bicycle states (6): surge u, sway vy, yaw rate r, lateral offset n, heading error xi, steer delta.
Controls: steer rate, front/rear longitudinal force, MGU-K deployment. Tyres: Fy = D sin(C atan(B
alpha)) per axle with D = mu(N)*N, and a friction ellipse per axle against that axle's Fx.
Idealisations, all deliberate and all flattering: free brake bias, no differential, no
left/right transfer, steer rate unbounded in practice (reported if it binds).

Usage:
  .venv/bin/python python_scripts/proto_bicycle.py --track suzuka --spacing 10
  .venv/bin/python python_scripts/proto_bicycle.py --track suzuka --spacing 5 --rust
Needs data/<slug>_{curvature_debug,aero_params,track_boundaries}.csv (what the Rust CLI writes).
"""

import argparse
import sys
import time
from pathlib import Path

import casadi as ca
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from measure_ggv import _basis, _basis_d1, _basis_d2, _design  # noqa: E402
from fit_tyre_law import CZA_F, CZA_R, LF, LR, K_AXLE_TUM, LIFT_TO_DRAG_TUM  # noqa: E402

REPO = Path(__file__).resolve().parent.parent
DATA = REPO / "data"
G = 9.81

# --- mirrors of src/api.rs (the car) ---
MASS = 734.0
P_ICE = 625_000.0 / MASS
P_MGUK = 120_000.0 / MASS
ERS_BUDGET = 4_000_000.0 / MASS          # J/kg per lap
MU_LAT_PM, MU_LON_PM = 1.6, 1.55

# --- mirrors of src/vehicle.rs ---
WHEELBASE = LF + LR
CG_HEIGHT = 0.335
MU0_VEHICLE = 2.1
IZ = 560.0                                # kg m^2, see check_yaw_demand.py
TYRE_B, TYRE_C = 7.8, 1.9                 # Fy = D sin(C atan(B alpha)): peak at ~8 deg slip

X_MIN, X_MAX = 8.0**2, 120.0**2


def load_track(slug, spacing, pin=None):
    """Coarse periodic grid exactly as optimal::coarse_grid / coarsen_periodic build it."""
    curv = pd.read_csv(DATA / f"{slug}_curvature_debug.csv")
    full = curv["Curvature"].to_numpy()
    full_ds = float(curv["Distance"].iloc[1] - curv["Distance"].iloc[0])
    n_full = len(full)
    length = n_full * full_ds
    m = max(int(round(length / spacing)), 3)
    ds = length / m
    pos = np.arange(m) * ds / full_ds
    i0 = np.floor(pos).astype(int)
    frac = pos - i0
    kappa = full[i0 % n_full] * (1 - frac) + full[(i0 + 1) % n_full] * frac

    b = pd.read_csv(DATA / f"{slug}_track_boundaries.csv")
    half = (b["n_left"] - b["n_right"]) / 2
    centre = (b["n_left"] + b["n_right"]) / 2
    usable = (half - 1.0).clip(lower=0.0)          # track.rs: car half width 1 m off each side
    centre = np.clip(centre, -usable, usable)      # and the registration-error clamp
    s_b = b["s"].to_numpy()
    s_c = np.arange(m) * ds
    n_left = np.interp(s_c, s_b, (centre + usable).to_numpy())
    n_right = np.interp(s_c, s_b, (centre - usable).to_numpy())
    if pin is not None:                            # check_solver.py's pinned-width regression
        n_left, n_right = np.full(m, pin), np.full(m, -pin)

    aero = pd.read_csv(DATA / f"{slug}_aero_params.csv")
    return dict(slug=slug, N=m, ds=ds, kappa=kappa, n_left=n_left, n_right=n_right,
                c_l_repo=float(aero["c_l"].iloc[0]), c_d=float(aero["c_d"].iloc[0]))


def two_pass(tr):
    """Crude warm start: solver.rs's corner limit plus a forward/backward sweep (3 laps)."""
    k, ds, c_l, c_d = np.abs(tr["kappa"]), tr["ds"], tr["c_l_repo"], tr["c_d"]
    p_pk = P_ICE + P_MGUK
    v_top = (p_pk / c_d) ** (1 / 3)
    denom = k - MU_LAT_PM * c_l
    v = np.where(denom <= 0, v_top, np.sqrt(MU_LAT_PM * G / np.maximum(denom, 1e-12)))
    v = np.minimum(v, v_top)
    n = len(v)
    v3 = np.tile(v, 3)
    k3 = np.tile(k, 3)

    def a_lon(vi, ki):
        g_eff = G + c_l * vi**2
        ratio = min(vi**2 * ki / (MU_LAT_PM * g_eff), 1.0)
        return MU_LON_PM * g_eff * np.sqrt(1 - ratio**2)

    for i in range(len(v3) - 2, -1, -1):
        a = max(a_lon(v3[i], k3[i]) + c_d * v3[i + 1] ** 2, 0.0)
        v3[i] = min(v3[i], np.sqrt(v3[i + 1] ** 2 + 2 * a * ds))
    for i in range(1, len(v3)):
        a = max(min(a_lon(v3[i - 1], k3[i - 1]), p_pk / v3[i - 1]) - c_d * v3[i - 1] ** 2, 0.0)
        v3[i] = min(v3[i], np.sqrt(v3[i - 1] ** 2 + 2 * a * ds))
    return np.maximum(v3[n:2 * n], 8.5)


def nxt(v):
    return ca.vertcat(v[1:], v[0])


def prev(v):
    return ca.vertcat(v[-1], v[:-1])


def make_solver(opti, max_iter=3000):
    opti.solver("ipopt",
                {"expand": True, "print_time": False},
                {"max_iter": max_iter, "tol": 1e-6, "acceptable_tol": 1e-4, "print_level": 0,
                 "mu_strategy": "monotone", "mu_init": 1e-3, "sb": "yes"})


def solve_pm(tr, v0, mid=False):
    """Point mass on the fixed line: the Rust MinTimeProblem without DRS or the rate cap."""
    N, ds, kappa, c_l, c_d = tr["N"], tr["ds"], tr["kappa"], tr["c_l_repo"], tr["c_d"]
    opti = ca.Opti()
    x = opti.variable(N)
    u = opti.variable(N)
    pk = opti.variable(N)
    opti.subject_to(opti.bounded(X_MIN, x, X_MAX))
    opti.subject_to(opti.bounded(-100, u, 100))
    opti.subject_to(opti.bounded(0, pk, P_MGUK))
    opti.subject_to(nxt(x) - x - ds * (u + nxt(u)) == 0)
    g_eff = G + c_l * x
    ellipse = (x * kappa / (MU_LAT_PM * g_eff)) ** 2 + ((u + c_d * x) / (MU_LON_PM * g_eff)) ** 2
    opti.subject_to(ellipse <= 1)
    if mid:
        x_m, u_m = 0.5 * (x + nxt(x)), 0.5 * (u + nxt(u))
        k_m = 0.5 * (kappa + np.roll(kappa, -1))
        g_m = G + c_l * x_m
        opti.subject_to((x_m * k_m / (MU_LAT_PM * g_m)) ** 2 + ((u_m + c_d * x_m) / (MU_LON_PM * g_m)) ** 2 <= 1)
    opti.subject_to(u <= (P_ICE + pk) / ca.sqrt(x) - c_d * x)
    inv_v = 1 / ca.sqrt(x)
    opti.subject_to(ca.sum1(ds * 0.5 * (pk * inv_v + nxt(pk * inv_v))) <= ERS_BUDGET)
    opti.minimize(ca.sum1(ds * 0.5 * (inv_v + nxt(inv_v))))
    x0 = v0**2
    opti.set_initial(x, x0)
    opti.set_initial(u, 0.5 * (np.roll(x0, -1) - x0) / ds)
    opti.set_initial(pk, 0.5 * P_MGUK)
    make_solver(opti)
    sol = opti.solve()
    return float(sol.value(opti.f)), np.sqrt(sol.value(x)), sol.value(pk)


def steering_rate_limit(tr):
    """api::steering_rate_limit: p99 of |dkappa/dt| the real car managed on this grid."""
    ref = pd.read_csv(DATA / f"{tr['slug']}_reference_lap.csv")
    s = np.arange(tr["N"]) * tr["ds"]
    v = np.interp(s, ref["Distance"], ref["Speed"] / 3.6)
    rate = np.abs(np.roll(tr["kappa"], -1) - tr["kappa"]) / tr["ds"] * v
    return float(np.sort(rate)[int(tr["N"] * 0.99)])


def solve_pm_free(tr, v0, pm_pk, omega, mid=False, out=None):
    """Point mass with a free line: the Rust RacingLineProblem (staggered xi, free curvature,
    steering-rate cap), minus DRS. The control for every bicycle comparison on the same grid."""
    N, ds, kref, c_l, c_d = tr["N"], tr["ds"], tr["kappa"], tr["c_l_repo"], tr["c_d"]
    kref_next = np.roll(kref, -1)
    opti = ca.Opti()

    def var(lb, ub, init):
        v = opti.variable(N)
        opti.subject_to(opti.bounded(lb, v, ub))
        opti.set_initial(v, init)
        return v

    x0 = v0**2
    x = var(X_MIN, X_MAX, x0)
    u = var(-100.0, 100.0, 0.5 * (np.roll(x0, -1) - x0) / ds)
    nn = var(tr["n_right"], tr["n_left"], 0.0)
    xi = var(-1.2, 1.2, 0.0)          # on the segment i -> i+1
    kap = var(-0.3, 0.3, kref)
    pk = var(0.0, P_MGUK, pm_pk)
    h = 1 - 0.5 * (nn * kref + nxt(nn) * kref_next)
    q = h / ca.cos(xi)                 # path length driven per unit of reference-line length
    opti.subject_to(nxt(x) - x - ds * q * (u + nxt(u)) == 0)
    opti.subject_to(nxt(nn) - nn - ds * h * ca.tan(xi) == 0)
    opti.subject_to(xi - prev(xi) - ds * (kap * 0.5 * (prev(q) + q) - kref) == 0)
    g_eff = G + c_l * x
    opti.subject_to((x * kap / (MU_LAT_PM * g_eff)) ** 2 + ((u + c_d * x) / (MU_LON_PM * g_eff)) ** 2 <= 1)
    if mid:
        x_m, u_m, k_m = 0.5 * (x + nxt(x)), 0.5 * (u + nxt(u)), 0.5 * (kap + nxt(kap))
        g_m = G + c_l * x_m
        opti.subject_to((x_m * k_m / (MU_LAT_PM * g_m)) ** 2 + ((u_m + c_d * x_m) / (MU_LON_PM * g_m)) ** 2 <= 1)
    opti.subject_to(u <= (P_ICE + pk) / ca.sqrt(x) - c_d * x)
    opti.subject_to((nxt(kap) - kap) ** 2 * x <= (omega * ds) ** 2)
    inv_v = 1 / ca.sqrt(x)
    opti.subject_to(ca.sum1(ds * q * 0.5 * (pk * inv_v + nxt(pk * inv_v))) <= ERS_BUDGET)
    opti.minimize(ca.sum1(ds * q * 0.5 * (inv_v + nxt(inv_v))))
    make_solver(opti)
    sol = opti.solve()
    if out is not None:                      # for diagnostics: hand the solution back
        out.update(n=sol.value(nn), kappa=sol.value(kap), x=sol.value(x), xi=sol.value(xi))
    return float(sol.value(opti.f))


def offset_spline(tr, knot_m):
    """Sparse (N x M) maps from B-spline coefficients c of the lateral offset to n, n', n'' at the
    nodes, plus the reference curvature's derivative. The spline's curvature is exact, so a wiggle
    can only exist if its knots can carry it -- unlike a free value per node, whose curvature is a
    second difference that reads a short wiggle as much flatter than the path really is."""
    N, ds = tr["N"], tr["ds"]
    length = N * ds
    m = max(int(round(length / knot_m)), 8)
    h = length / m
    t = np.arange(N) * ds
    b0 = _design(t, h, m, _basis).tocsc()
    b1 = (_design(t, h, m, _basis_d1) / h).tocsc()
    b2 = (_design(t, h, m, _basis_d2) / h**2).tocsc()
    kref = tr["kappa"]
    dkref = (np.roll(kref, -1) - np.roll(kref, 1)) / (2 * ds)
    return m, ca.DM(b0), ca.DM(b1), ca.DM(b2), dkref


def offset_spline_mid(tr, knot_m):
    """n and n' of the same offset spline at the segment midpoints (staggered grid)."""
    N, ds = tr["N"], tr["ds"]
    length = N * ds
    m = max(int(round(length / knot_m)), 8)
    h = length / m
    t = (np.arange(N) + 0.5) * ds
    return ca.DM(_design(t, h, m, _basis).tocsc()), ca.DM((_design(t, h, m, _basis_d1) / h).tocsc())


def solve_pm_free_spline(tr, v0, pm_pk, omega, knot_m=12.0, mid=False, out=None):
    """Point mass, free line, offset as a periodic cubic B-spline (exact path geometry).

    With h = 1 - n*kref:   tan(xi) = n'/h,   q = sqrt(h^2 + n'^2)   (path length per unit s),
    xi' = (h*n'' - n'*h')/(h^2 + n'^2) with h' = -n'*kref - n*kref',   kappa = (kref + xi')/q.
    No xi or kappa variables, no defect equations."""
    N, ds, kref, c_l, c_d = tr["N"], tr["ds"], tr["kappa"], tr["c_l_repo"], tr["c_d"]
    m, b0, b1, b2, dkref = offset_spline(tr, knot_m)
    opti = ca.Opti()
    c = opti.variable(m)
    opti.set_initial(c, 0.0)
    nn, n1, n2 = b0 @ c, b1 @ c, b2 @ c
    opti.subject_to(nn >= tr["n_right"])
    opti.subject_to(nn <= tr["n_left"])

    x0 = v0**2
    x = opti.variable(N)
    u = opti.variable(N)
    pk = opti.variable(N)
    opti.subject_to(opti.bounded(X_MIN, x, X_MAX))
    opti.subject_to(opti.bounded(-100, u, 100))
    opti.subject_to(opti.bounded(0, pk, P_MGUK))
    opti.set_initial(x, x0)
    opti.set_initial(u, 0.5 * (np.roll(x0, -1) - x0) / ds)
    opti.set_initial(pk, pm_pk)

    h = 1 - nn * kref
    dh = -n1 * kref - nn * dkref
    q = ca.sqrt(h**2 + n1**2)
    xi_p = (h * n2 - n1 * dh) / (h**2 + n1**2)
    kap = (kref + xi_p) / q

    opti.subject_to(nxt(x) - x - ds * (q * u + nxt(q * u)) == 0)
    g_eff = G + c_l * x
    opti.subject_to((x * kap / (MU_LAT_PM * g_eff)) ** 2 + ((u + c_d * x) / (MU_LON_PM * g_eff)) ** 2 <= 1)
    if mid:
        x_m, u_m, k_m = 0.5 * (x + nxt(x)), 0.5 * (u + nxt(u)), 0.5 * (kap + nxt(kap))
        g_m = G + c_l * x_m
        opti.subject_to((x_m * k_m / (MU_LAT_PM * g_m)) ** 2 + ((u_m + c_d * x_m) / (MU_LON_PM * g_m)) ** 2 <= 1)
    opti.subject_to(u <= (P_ICE + pk) / ca.sqrt(x) - c_d * x)
    opti.subject_to((nxt(kap) - kap) ** 2 * x <= (omega * ds) ** 2)
    inv_v = 1 / ca.sqrt(x)
    opti.subject_to(ca.sum1(ds * 0.5 * (q * pk * inv_v + nxt(q * pk * inv_v))) <= ERS_BUDGET)
    opti.minimize(ca.sum1(ds * 0.5 * (q * inv_v + nxt(q * inv_v))))
    make_solver(opti)
    sol = opti.solve()
    if out is not None:
        out.update(n=sol.value(nn), kappa=sol.value(kap), x=sol.value(x), knots=m)
    return float(sol.value(opti.f))


def vehicle_config(kind, mu_lon_ratio, iz_scale, tr):
    """Parameters of the bicycle's grip law for 'structure' or 'vehicle'."""
    if kind == "structure":
        return dict(mu0=MU_LAT_PM, k=0.0, ratio=MU_LON_PM / MU_LAT_PM, h=0.0,
                    phi=LR / WHEELBASE, c_l=tr["c_l_repo"])
    return dict(mu0=MU0_VEHICLE, k=K_AXLE_TUM, ratio=mu_lon_ratio, h=CG_HEIGHT,
                phi=CZA_F / (CZA_F + CZA_R), c_l=LIFT_TO_DRAG_TUM * tr["c_d"])


def solve_bike(tr, kind, v0, pm_pk, free, mu_lon_ratio=0.90, iz_scale=1.0, max_iter=3000, awd=False, steer_rate=1.0, mid=False, knot_m=0.0):
    N, ds, kappa, c_d = tr["N"], tr["ds"], tr["kappa"], tr["c_d"]
    p = vehicle_config(kind, mu_lon_ratio, iz_scale, tr)
    a_f, b_r, L = LF, LR, WHEELBASE
    iz_m = IZ * iz_scale / MASS
    nf0, nr0 = G * b_r / L, G * a_f / L

    opti = ca.Opti()

    def var(lb, ub, init):
        v = opti.variable(N)
        opti.subject_to(opti.bounded(lb, v, ub))
        opti.set_initial(v, init)
        return v

    # warm start: the point-mass solution laid on the reference line, kinematic steer
    r0 = v0 * kappa
    dl0 = L * kappa
    ax = 0.5 * (np.roll(v0, -1) ** 2 - v0**2) / ds
    fx_tot = ax + c_d * v0**2
    fxr0 = np.where(fx_tot > 0, fx_tot, 0.6 * fx_tot)
    fxf0 = np.where(fx_tot > 0, 0.0, 0.4 * fx_tot)

    u = var(8.0, 120.0, v0)
    vy = var(-15.0, 15.0, 0.0)
    r = var(-1.0, 1.0, r0)
    spline = free and knot_m > 0
    if spline:
        # offset = periodic cubic B-spline: n, n' exact, so the car's velocity direction (xi + beta)
        # must equal the path direction atan2(n', h) -- xi is then algebraic, not a variable.
        m_ctrl, b0, _, _, _ = offset_spline(tr, knot_m)
        mid0, mid1 = offset_spline_mid(tr, knot_m)
        coef = opti.variable(m_ctrl)
        opti.set_initial(coef, 0.0)
        nn = b0 @ coef
        opti.subject_to(nn >= tr["n_right"])
        opti.subject_to(nn <= tr["n_left"])
        xi_s = None
    else:
        nn = var(tr["n_right"] if free else 0.0, tr["n_left"] if free else 0.0, 0.0)
        xi_s = var(-1.2, 1.2, 0.0)   # heading error on the SEGMENT i -> i+1 (staggered grid, see below)
    dl = var(-0.4, 0.4, dl0)
    ddl = var(-steer_rate, steer_rate, 0.0)
    fxf = var(-150.0, 80.0 if awd else 0.0, fxf0)
    fxr = var(-150.0, 80.0, fxr0)
    pk = var(0.0, P_MGUK, pm_pk)

    def tyres(u, vy, r, dl, fxf, fxr):
        """Axle loads, peak forces, slip angles and lateral forces, per unit mass, at any state."""
        ax_net = fxf + fxr - c_d * u**2
        transfer = p["h"] / L * ax_net
        aero = p["c_l"] * u**2
        nf = nf0 + p["phi"] * aero - transfer
        nr = nr0 + (1 - p["phi"]) * aero + transfer
        pyf = (p["mu0"] - p["k"] * (nf - nf0)) * nf
        pyr = (p["mu0"] - p["k"] * (nr - nr0)) * nr
        alpha_f = dl - ca.atan2(vy + a_f * r, u)
        alpha_r = -ca.atan2(vy - b_r * r, u)
        fyf = pyf * ca.sin(TYRE_C * ca.atan(TYRE_B * alpha_f))
        fyr = pyr * ca.sin(TYRE_C * ca.atan(TYRE_B * alpha_r))
        return nf, nr, pyf, pyr, alpha_f, alpha_r, fyf, fyr

    nf, nr, pyf, pyr, alpha_f, alpha_r, fyf, fyr = tyres(u, vy, r, dl, fxf, fxr)

    # equations of motion
    fy_f_body = fyf * ca.cos(dl) + fxf * ca.sin(dl)
    fx_f_body = fxf * ca.cos(dl) - fyf * ca.sin(dl)
    u_dot = r * vy + fx_f_body + fxr - c_d * u**2
    vy_dot = -r * u + fy_f_body + fyr
    r_dot = (a_f * fy_f_body - b_r * fyr) / iz_m
    # Heading lives on segments, not nodes. With xi on the nodes and trapezoid collocation, an
    # alternating +A/-A pattern in dn/ds has a segment-average of exactly zero, so n never has to
    # move to pay for it: the odd-even null space DISCUSSION.md V6/V7 found and cured the same way.
    um, vm = 0.5 * (u + nxt(u)), 0.5 * (vy + nxt(vy))
    k_next = np.roll(kappa, -1)
    if spline:
        k_mid = 0.5 * (kappa + k_next)
        h_mid = 1 - (mid0 @ coef) * k_mid
        xi_s = ca.atan2((mid1 @ coef), h_mid) - ca.atan2(vm, um)   # path direction - sideslip
    xi_n = 0.5 * (xi_s + prev(xi_s))
    sdot = (u * ca.cos(xi_n) - vy * ca.sin(xi_n)) / (1 - nn * kappa)
    for state, dot in ((u, u_dot), (vy, vy_dot), (r, r_dot), (dl, ddl)):
        d = dot / sdot
        opti.subject_to(nxt(state) - state - ds * 0.5 * (d + nxt(d)) == 0)
    if not spline:
        h_m = 1 - 0.5 * (nn * kappa + nxt(nn) * k_next)
        dn_ds = (um * ca.sin(xi_s) + vm * ca.cos(xi_s)) * h_m / (um * ca.cos(xi_s) - vm * ca.sin(xi_s))
        opti.subject_to(nxt(nn) - nn - ds * dn_ds == 0)                  # offset, per segment
    opti.subject_to(xi_s - prev(xi_s) - ds * (r / sdot - kappa) == 0)   # heading, per node

    # per-axle friction ellipse against the longitudinal force, power, budget
    opti.subject_to((fxf / (p["ratio"] * pyf)) ** 2 + (fyf / pyf) ** 2 <= 1)
    opti.subject_to((fxr / (p["ratio"] * pyr)) ** 2 + (fyr / pyr) ** 2 <= 1)
    if mid:
        # The same constraint halfway along every segment, on the linearly interpolated state:
        # exactly what the trapezoid collocation implies between nodes. Without it the ellipse is
        # enforced only where the solver chooses to put its low-demand phase (DISCUSSION.md V13).
        avg = lambda v: 0.5 * (v + nxt(v))  # noqa: E731
        _, _, pyf_m, pyr_m, _, _, fyf_m, fyr_m = tyres(*(avg(v) for v in (u, vy, r, dl, fxf, fxr)))
        opti.subject_to((avg(fxf) / (p["ratio"] * pyf_m)) ** 2 + (fyf_m / pyf_m) ** 2 <= 1)
        opti.subject_to((avg(fxr) / (p["ratio"] * pyr_m)) ** 2 + (fyr_m / pyr_m) ** 2 <= 1)
    opti.subject_to((fxr + fxf) * u <= P_ICE + pk if awd else fxr * u <= P_ICE + pk)
    inv = 1 / sdot
    opti.subject_to(ca.sum1(ds * 0.5 * (pk * inv + nxt(pk * inv))) <= ERS_BUDGET)
    opti.subject_to(nf > 0.5)
    opti.subject_to(nr > 0.5)
    opti.minimize(ca.sum1(ds * 0.5 * (inv + nxt(inv))))

    make_solver(opti, max_iter)
    try:
        sol = opti.solve()
        ok = True
    except RuntimeError:
        sol = opti.debug
        ok = False
    stats = opti.stats()
    val = lambda e: np.asarray(sol.value(e)).ravel()  # noqa: E731
    out = dict(
        time=float(sol.value(opti.f)), ok=ok and stats["success"], iters=stats["iter_count"],
        status=stats["return_status"],
        max_ddelta=float(np.abs(val(ddl)).max()), max_alpha_deg=float(np.degrees(np.abs(val(alpha_f))).max()),
        max_alpha_r_deg=float(np.degrees(np.abs(val(alpha_r))).max()),
        max_vy=float(np.abs(val(vy)).max()), mean_abs_n=float(np.abs(val(nn)).mean()),
        max_abs_n=float(np.abs(val(nn)).max()), max_xi=float(np.abs(val(xi_s)).max()),
        v=val(u),
    )
    return out


def rust_reference(slug, spacing):
    """Rust point-mass lap times at this spacing, for context (needs a release build)."""
    import check_solver as cs
    base = cs.solve(slug, spacing)
    pinned = cs.pin_track(slug, cs.PIN_1CM)
    try:
        weave = cs.solve(pinned, spacing)
    finally:
        cs.remove_pinned(pinned)
    return base, weave


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--track", default="suzuka")
    ap.add_argument("--spacing", type=float, default=10.0, help="collocation spacing, m (5 = the Rust default)")
    ap.add_argument("--mu-lon-ratio", type=float, default=0.90, help="vehicle law's mu_x/mu_y")
    ap.add_argument("--iz-scale", type=float, default=1.0)
    ap.add_argument("--awd", action="store_true", help="let the front axle drive too (the point mass implicitly does)")
    ap.add_argument("--steer-rate", type=float, default=1.0,
                    help="road-wheel steer-rate bound, rad/s. An ESTIMATE (~0.8 for a driver turning 90 deg of wheel in 0.2 s); sweep it")
    ap.add_argument("--mid", action="store_true",
                    help="also enforce every friction ellipse at segment midpoints (point mass and bicycle)")
    ap.add_argument("--knot", type=float, default=0.0,
                    help="offset B-spline knot spacing in m (0 = one free value per node, the old formulation); 12 = repo's centreline resolution")
    ap.add_argument("--kinds", nargs="+", default=["structure", "vehicle"])
    ap.add_argument("--rust", action="store_true", help="also run the Rust solver (fixed, racing, pinned 1 cm)")
    args = ap.parse_args()
    slug = args.track.lower()

    tr = load_track(slug, args.spacing)
    print(f"{slug}: {tr['N']} nodes at {tr['ds']:.2f} m, lap {tr['N'] * tr['ds']:.0f} m, "
          f"c_d {tr['c_d']:.5f}, repo c_l {tr['c_l_repo']:.5f}, physical c_l {LIFT_TO_DRAG_TUM * tr['c_d']:.5f}\n")

    v0 = two_pass(tr)
    pm_rows = {}
    t0 = time.time()
    t_pm, v_pm, pk_pm = solve_pm(tr, v0, mid=args.mid)
    print(f"point mass, fixed line (CasADi)        {t_pm:8.3f} s   [{time.time() - t0:.0f}s]")

    omega = steering_rate_limit(tr)
    for label, pin in (("free", None), ("tracked (+-1 cm)", 0.01)):
        trk = load_track(slug, args.spacing, pin=pin) if pin else tr
        t0 = time.time()
        pm_t = (solve_pm_free_spline(trk, v_pm, pk_pm, omega, args.knot, mid=args.mid) if args.knot > 0
                else solve_pm_free(trk, v_pm, pk_pm, omega, mid=args.mid))
        pm_rows[label] = pm_t
        print(f"point mass {label:17s}                {pm_t:8.3f} s   [{time.time() - t0:.0f}s]  (rate cap {omega:.3f})")
    rows = {}
    for kind in args.kinds:
        for label, pin in (("free", None), ("tracked (+-1 cm)", 0.01)):
            trk = load_track(slug, args.spacing, pin=pin) if pin else tr
            t0 = time.time()
            res = solve_bike(trk, kind, v_pm, pk_pm, True, args.mu_lon_ratio, args.iz_scale,
                             awd=args.awd, steer_rate=args.steer_rate, mid=args.mid, knot_m=args.knot)
            rows[(kind, label)] = res
            flag = "" if res["ok"] else f"   ** {res['status']} **"
            print(f"bicycle {kind:9s} {label:17s}      {res['time']:8.3f} s   [{time.time() - t0:.0f}s, {res['iters']} it]{flag}")

    # No exact n = 0 run: holding the centre of mass on a noisy spline to the millimetre demands
    # high-frequency steering a point mass never needs, and its time got WORSE as the grid
    # refined (+0.2, +1.8, +3.7 s over the point mass at 25/10/5 m). Within +-1 cm it can wiggle.
    print("\nreading (positive = the bicycle is slower):")
    print(f"  point mass, same grid: fixed {t_pm:.3f} | tracked {pm_rows['tracked (+-1 cm)']:.3f} "
          f"(its weave {t_pm - pm_rows['tracked (+-1 cm)']:.3f}) | free {pm_rows['free']:.3f} "
          f"(racing gain {t_pm - pm_rows['free']:.3f})")
    for kind in args.kinds:
        fr, tk = rows[(kind, "free")], rows[(kind, "tracked (+-1 cm)")]
        note = ("(< 0 would mean it gains time from a 1 cm corridor: an artefact)" if kind == "structure"
                else "(different grip law from the point mass, so < 0 is NOT an artefact here)")
        print(f"  {kind:9s} tracked line vs point-mass fixed line {tk['time'] - t_pm:+7.3f} s   {note}")
        print(f"            free line vs point-mass free line {fr['time'] - pm_rows['free']:+7.3f} s "
              f"({100 * (fr['time'] / pm_rows['free'] - 1):+.1f}%)")
        print(f"            free line: gain over its tracked line {tk['time'] - fr['time']:.3f} s;"
              f" peak slip F/R {fr['max_alpha_deg']:.1f}/{fr['max_alpha_r_deg']:.1f} deg;"
              f" steer rate {fr['max_ddelta']:.2f} of {args.steer_rate:g} rad/s allowed;"
              f" max |n| {fr['max_abs_n']:.1f} m; max |xi| {np.degrees(fr['max_xi']):.0f} deg")
    if args.rust:
        base, weave = rust_reference(slug, args.spacing)
        print(f"\nRust point mass at {args.spacing:g} m: fixed {base['fixed']:.3f}  racing {base['racing']:.3f}  "
              f"(gain {base['fixed'] - base['racing']:.3f})  pinned-1cm racing {weave['racing']:.3f} "
              f"(weave {weave['fixed'] - weave['racing']:.3f})")


if __name__ == "__main__":
    main()
