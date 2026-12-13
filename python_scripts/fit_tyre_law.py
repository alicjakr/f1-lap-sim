"""Fit the load-sensitive tyre law behind src/vehicle.rs to the driver's apex grip.

The solver's grip law is  a_lat = mu_lat*(G + c_l*v^2)  with c_l a lumped fit parameter that
absorbs any grip error (DISCUSSION.md V13: driver median apex g exceeds this ceiling by 14-38%
between 20 and 50 m/s). vehicle.rs replaces it with physical pieces:

    N         = G + c_l*v^2                     load per unit mass (m/s^2), c_l from real aero
    mu(N)     = mu0 - k*(N - G)                 grip falls as the tyre is loaded harder
    a_lat_max = mu(N)*N

This script measures mu0 and k from the same 184 apexes measure_ggv.py --apex uses. The aero is
NOT fitted: c_l per circuit = (lift/drag) * c_d, with c_d from derive_downforce.py (top speed,
independent of grip) and lift/drag from TUM's public F1 parameter set. Pinning it is what keeps
mu0 and k from absorbing an aero error, which is exactly what the lumped c_l does today.

What an apex is, and why the fit is a quantile: the driver is rarely exactly at the limit at the
speed minimum, so an apex is a lower bound on what the car can do. The median therefore
understates the ceiling and the tail overstates it (curvature artefacts reach 6+ g, and V9 showed
that filtering them by magnitude biases the estimate the other way). So the fit is reported at
several quantiles, with a bootstrap over circuits; the spread IS the uncertainty.

k here is on the *total* load. vehicle.rs applies the same law per axle, where the equivalent is
k_axle = k_total / (w_f^2 + w_r^2). TUM publishes its own per-axle slope, printed as a cross-check.

Reads data/ only (no network); writes nothing.

Usage:
  python python_scripts/fit_tyre_law.py
  python python_scripts/fit_tyre_law.py --lift-to-drag 2.9      # V5's value instead of TUM's
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.signal import find_peaks, savgol_filter

sys.path.insert(0, str(Path(__file__).resolve().parent))
from measure_ggv import GRID_DS_M, pspline_curvature  # noqa: E402

REPO = Path(__file__).resolve().parent.parent
G = 9.81

# TUM laptime-simulation, laptimesim/input/vehicles/F1_Shanghai.ini (LGPL-3.0). Duplicated in
# src/vehicle.rs for the same reason derive_downforce.py duplicates api.rs constants.
LF, LR = 1.968, 1.632                      # CG to front / rear axle, m
WHEELBASE = LF + LR
FRONT_WEIGHT = LR / WHEELBASE              # static front load share
TUM_MASS, RHO = 733.0, 1.18                # TUM's car: only for TUM's own c_l, printed as a cross-check
SIM_MASS = 734.0                           # src/api.rs MASS_KG: what the slope is converted with
CZA_F, CZA_R, CDA = 2.20, 2.68, 1.56       # m^2
LIFT_TO_DRAG_TUM = (CZA_F + CZA_R) / CDA   # 3.13
DMU_DFZ_TUM = 5.0e-5                       # per N of tyre load, magnitude
K_AXLE_TUM = DMU_DFZ_TUM * SIM_MASS        # same slope per (m/s^2) of load per unit mass (Fz = m*N)

BIN_WIDTH = 5.0       # m/s^2 of load above static
MIN_BIN_SAMPLES = 8
QUANTILES = (0.5, 0.6, 0.75)
BOOTSTRAPS = 300


def apexes(lift_to_drag):
    """One row per driver apex: speed, lateral acceleration, and that circuit's physical c_l."""
    rows = []
    for geo in sorted((REPO / "data").glob("*_track_geometry.csv")):
        slug = geo.name[: -len("_track_geometry.csv")]
        ref = REPO / "data" / f"{slug}_reference_lap.csv"
        aero = REPO / "data" / f"{slug}_aero_params.csv"
        if not (ref.exists() and aero.exists()):
            continue
        g, r = pd.read_csv(geo), pd.read_csv(ref)
        if not (g["Distance"].values == r["Distance"].values).all():
            continue
        c_l = lift_to_drag * float(pd.read_csv(aero)["c_d"].iloc[0])
        s, xy, spd = g["Distance"].values, g[["X", "Y"]].values, r["Speed"].values / 3.6
        keep = np.append(np.diff(s) > 0, True)
        s, xy, spd = s[keep], xy[keep], spd[keep]
        length = float(s[-1]) + float(np.hypot(*(xy[0] - xy[-1])))
        grid = np.arange(s[0], s[-1], GRID_DS_M)
        kappa = np.abs(pspline_curvature(s, xy[:, 0], xy[:, 1], length, grid))
        v = savgol_filter(np.interp(grid, s, spd), 5, 2)
        for i in find_peaks(-v, prominence=4.0)[0]:
            rows.append((slug, v[i], v[i] ** 2 * kappa[i], c_l))
    d = pd.DataFrame(rows, columns=["track", "v", "a_lat", "c_l"])
    d["load"] = G + d["c_l"] * d["v"] ** 2          # N, m/s^2 per unit mass
    d["mu_eff"] = d["a_lat"] / d["load"]            # the grip coefficient this apex implies
    d["x"] = d["load"] - G                          # load above static
    return d


def binned_quantile(d, q):
    edges = np.arange(0.0, d["x"].max() + BIN_WIDTH, BIN_WIDTH)
    xs, ys = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (d["x"] >= lo) & (d["x"] < hi)
        if m.sum() >= MIN_BIN_SAMPLES:
            xs.append(d.loc[m, "x"].median())
            ys.append(d.loc[m, "mu_eff"].quantile(q))
    return np.array(xs), np.array(ys)


def fit_both(d, q):
    """(mu0, k_total, rms_sensitive, mu_const, rms_const) fitted to the per-bin quantile."""
    x, y = binned_quantile(d, q)
    if len(x) < 3:
        return None
    slope, intercept = np.polyfit(x, y, 1)
    rms_sens = float(np.sqrt(np.mean((intercept + slope * x - y) ** 2)))
    mu_c = float(np.mean(y))
    rms_const = float(np.sqrt(np.mean((mu_c - y) ** 2)))
    return intercept, -slope, rms_sens, mu_c, rms_const


def bootstrap_k(d, q, rng):
    """Resample whole circuits, not apexes: apexes within a circuit share geometry and aero."""
    tracks = d["track"].unique()
    ks = []
    for _ in range(BOOTSTRAPS):
        pick = rng.choice(tracks, size=len(tracks), replace=True)
        res = fit_both(pd.concat([d[d["track"] == t] for t in pick]), q)
        if res is not None:
            ks.append(res[1])
    return np.percentile(ks, [2.5, 97.5])


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--lift-to-drag", type=float, default=LIFT_TO_DRAG_TUM,
                        help=f"physical Cl/Cd for c_l = (Cl/Cd)*c_d (default TUM's {LIFT_TO_DRAG_TUM:.2f}; V5 used 2.9)")
    args = parser.parse_args()

    d = apexes(args.lift_to_drag)
    w2 = FRONT_WEIGHT**2 + (1 - FRONT_WEIGHT) ** 2
    print(f"{len(d)} apexes, {d['track'].nunique()} circuits; Cl/Cd = {args.lift_to_drag:.2f}; "
          f"c_l median {d['c_l'].median():.5f} (TUM's own: {0.5 * RHO * (CZA_F + CZA_R) / TUM_MASS:.5f})")
    print(f"load above static: median {d['x'].median():.1f}, p95 {d['x'].quantile(.95):.1f} m/s^2; "
          f"implied mu_eff: median {d['mu_eff'].median():.2f}, p75 {d['mu_eff'].quantile(.75):.2f}\n")
    print("mu(N) = mu0 - k*(N - G) on total load, fitted to the per-bin quantile of the apex's implied mu")
    print(f"TUM's published slope, per axle: k_axle = {K_AXLE_TUM:.4f}  (-> k_total = {K_AXLE_TUM * w2:.4f})\n")
    print(f"{'quantile':>8} {'mu0':>6} {'k_total':>8} {'k 95% (circuit bootstrap)':>27} {'k_axle':>7} "
          f"{'rms sens':>9} {'const mu':>9} {'rms const':>10}")
    rng = np.random.default_rng(0)
    for q in QUANTILES:
        res = fit_both(d, q)
        if res is None:
            print(f"{q:8.2f}  too few populated bins")
            continue
        mu0, k, rms_s, mu_c, rms_c = res
        lo, hi = bootstrap_k(d, q, rng)
        print(f"{q:8.2f} {mu0:6.2f} {k:8.4f} {f'[{lo:.4f}, {hi:.4f}]':>27} {k / w2:7.4f} "
              f"{rms_s:9.3f} {mu_c:9.2f} {rms_c:10.3f}")
    # The slope is the poorly determined parameter (intervals above), and TUM measured it
    # independently, so the better-posed estimate pins it there and fits the level alone.
    k_pin = K_AXLE_TUM * w2
    print(f"\nWith k pinned to TUM's slope (k_total = {k_pin:.4f}), only mu0 is fitted:")
    print(f"{'quantile':>8} {'mu0':>6} {'rms':>7}   mu at the median apex load")
    x_med = float(d["x"].median())
    for q in QUANTILES:
        x, y = binned_quantile(d, q)
        mu0 = float(np.mean(y + k_pin * x))
        rms = float(np.sqrt(np.mean((mu0 - k_pin * x - y) ** 2)))
        print(f"{q:8.2f} {mu0:6.2f} {rms:7.3f}   {mu0 - k_pin * x_med:.2f}")
    print("\nrms columns: scatter of the bin values about each fitted law (smaller = better shape).")
    print("A k whose 95% interval includes 0 means the data cannot distinguish load-sensitive tyres "
          "from a constant mu.")


if __name__ == "__main__":
    main()
