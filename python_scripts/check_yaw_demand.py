"""How much yaw moment does a solved lap demand of the tyres?

Every loader returns the same dict, so the physics can treat all laps alike:
    s      arc length of each node (m)
    v      speed (m/s)
    kappa  signed path curvature (1/m)
    step   path length of segment i -> i+1 (m), wrapping the closed lap
    dt     time over that segment (s), trapezoid in 1/v like the solver's objective
"""

import argparse
import csv
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import uniform_filter1d
from scipy.signal import savgol_filter

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_solver import PIN_1CM, pin_track, remove_pinned, solve  # noqa: E402
from measure_ggv import GRID_DS_M, pspline_curvature  # noqa: E402

REPO = Path(__file__).resolve().parent.parent
DATA = REPO / "data"


def _warn_if_stale(path):
    """Solver outputs in data/ are not versioned; one left from an older build gives a
    plausible-looking lap from a different model (suzuka's optimal file was 89.25 s against 96.9 s)."""
    binary = REPO / "target/release/f1-lap-sim"
    if binary.exists() and path.stat().st_mtime < binary.stat().st_mtime:
        print(f"WARNING: {path.name} is older than the solver binary -- re-run the solve", file=sys.stderr)


def _lap(s, v, kappa, step):
    s, v, kappa, step = (np.asarray(a, dtype=float) for a in (s, v, kappa, step))
    dt = step * 0.5 * (1.0 / v + 1.0 / np.roll(v, -1))
    return {"s": s, "v": v, "kappa": kappa, "step": step, "dt": dt}


def load_c_l(slug):
    return float(pd.read_csv(DATA / f"{slug}_aero_params.csv")["c_l"].iloc[0])


def load_racing_line(slug):
    """Solved racing line (data/<slug>_racingline_path.csv, written by `racingline` mode)."""
    _warn_if_stale(DATA / f"{slug}_racingline_path.csv")
    df = pd.read_csv(DATA / f"{slug}_racingline_path.csv")
    missing = {"x_line", "y_line", "speed_kmh", "kappa", "a_lat"} - set(df.columns)
    if missing:
        raise ValueError(f"{slug}_racingline_path.csv lacks {sorted(missing)} (older build) -- "
                         f"re-run `cargo run --release -- {slug}`")
    x, y = df["x_line"].to_numpy(), df["y_line"].to_numpy()
    step = np.hypot(np.roll(x, -1) - x, np.roll(y, -1) - y)  # chord of the driven line, like export_lap.py
    v = df["speed_kmh"].to_numpy() / 3.6
    lap = _lap(df["s"], v, df["kappa"], step)
    # kappa and speed must reproduce the file's own a_lat, or a column/unit is wrong
    assert np.allclose(v**2 * lap["kappa"], df["a_lat"], rtol=1e-3, atol=1e-6), f"{slug}: kappa/speed != a_lat"
    return lap


def load_fixed_line(slug):
    """Fixed-line optimum: its speed (from `optimal` mode) on the reference line's own curvature."""
    path = DATA / f"{slug}_simulated_lap_optimal.csv"
    if not path.exists():
        raise FileNotFoundError(f"{path.name} missing -- run `cargo run --release -- {slug} optimal 5` first")
    _warn_if_stale(path)
    sim = pd.read_csv(path)
    curv = pd.read_csv(DATA / f"{slug}_curvature_debug.csv")  # 1 m grid of the fitted reference line
    s = sim["Distance"].to_numpy()
    kappa = np.interp(s, curv["Distance"], curv["Curvature"])
    step = np.diff(np.append(s, s[-1] + (s[1] - s[0])))  # uniform periodic grid: wrap segment = ds
    return _lap(s, sim["Speed"].to_numpy() / 3.6, kappa, step)


def load_reference_lap(slug):
    """The real car's lap: exported speed trace + curvature from the solver's own smoother,
    fitted to the same lap's X/Y (same method as measure_ggv.py --apex)."""
    g = pd.read_csv(DATA / f"{slug}_track_geometry.csv")
    r = pd.read_csv(DATA / f"{slug}_reference_lap.csv")
    if not (g["Distance"].values == r["Distance"].values).all():
        raise ValueError(f"{slug}: geometry and reference lap Distance axes differ")
    s, xy, spd = g["Distance"].to_numpy(), g[["X", "Y"]].to_numpy(), r["Speed"].to_numpy() / 3.6
    keep = np.append(np.diff(s) > 0, True)
    s, xy, spd = s[keep], xy[keep], spd[keep]
    length = float(s[-1]) + float(np.hypot(*(xy[0] - xy[-1])))
    grid = np.arange(s[0], s[-1], GRID_DS_M)
    kappa = pspline_curvature(s, xy[:, 0], xy[:, 1], length, grid)
    v = savgol_filter(np.interp(grid, s, spd), 5, 2)  # same light smoothing as --apex; telemetry is ~10 m sampled
    step = np.diff(np.append(grid, grid[0] + length))
    return _lap(grid, v, kappa, step)


def load_weave_line(slug, spacing=5.0):
    """Racing line solved with the corridor pinned to +-1 cm (check_solver's weave test), read
    back before the throwaway pinned copy of the data is deleted."""
    pinned = pin_track(slug, PIN_1CM)
    try:
        result = solve(pinned, spacing)
        if not result["ok"]:
            raise RuntimeError(f"pinned solve failed: {result['error']}")
        return load_racing_line(pinned)
    finally:
        remove_pinned(pinned)


# vehicle parameters
# mass and grip are the solver's own (api.rs)
G = 9.81
M = 734.0               # kg, as api.rs
MU = 1.6                # as api.rs mu_lat - same grip the point mass is allowed
WHEELBASE = 3.6         # m, estimate (2018 regulation maximum)
FRONT_WEIGHT = 0.455    # static front weight fraction, estimate
# Perantoni & Limebeer 2014 (Vehicle System Dynamics, 'Optimal control for a Formula One car with
# variable parameters', Table 4): Iz 450 kg m^2 for a 660 kg car, wheelbase 3.4 m. Scaled to this
# car as Iz ~ m*L^2 (same radius of gyration per wheelbase): 450 * 734/660 * (3.6/3.4)^2 = 561.
# Published for a 2013 car, not measured on the 2018 one -- the sweep in main() covers +-30%.
IZ_EST = 560.0
AERO_FRONT = 0.45       # fraction of downforce on the front axle, estimate
RATIO_CAP = 100.0       # a demand against ~zero headroom is "impossible", not a number to average

A = WHEELBASE * (1 - FRONT_WEIGHT)   # CG to front axle
B = WHEELBASE - A                    # CG to rear axle


def yaw_demand(lap, smooth=3):
    """Per segment i -> i+1: yaw acceleration, and the speed and lateral acceleration there.

    A point mass has no sideslip, so the chassis yaws exactly as the velocity turns: r = v*kappa.
    `smooth` is a wrap-around moving average (nodes) on r before differencing -- the free line's
    kappa can alternate node to node, which differences into noise. Use 1 for the raw value."""
    v, kappa, dt = lap["v"], lap["kappa"], lap["dt"]
    r = v * kappa
    if smooth > 1:
        r = uniform_filter1d(r, smooth, mode="wrap")
    rdot = (np.roll(r, -1) - r) / dt
    a_y = v**2 * kappa
    v_seg = 0.5 * (v + np.roll(v, -1))
    a_y_seg = 0.5 * (a_y + np.roll(a_y, -1))
    return rdot, v_seg, a_y_seg


def headroom(v, a_y, c_l, aero_front):
    """(lowest, highest) shift dF of lateral force between the axles the tyres can still make.

    Lateral balance fixes Fyf + Fyr = M*a_y, so the free quantity is dF:
        Fyf = (B/L)*M*a_y + dF        Fyr = (A/L)*M*a_y - dF        yaw moment = L*dF
    and each axle is capped at mu*Fz. a_y is signed, so no corner-direction bookkeeping is needed.
    Ignores longitudinal force (combined slip), so the real headroom is smaller than this."""
    fzf = M * G * B / WHEELBASE + aero_front * M * c_l * v**2
    fzr = M * G * A / WHEELBASE + (1 - aero_front) * M * c_l * v**2
    fyf0 = (B / WHEELBASE) * M * a_y # front's share of the lateral force
    fyr0 = (A / WHEELBASE) * M * a_y
    hi = np.minimum(MU * fzf - fyf0, MU * fzr + fyr0)
    lo = np.maximum(-MU * fzf - fyf0, fyr0 - MU * fzr)
    return lo, hi


def yaw_ratio(lap, c_l, iz=IZ_EST, aero_front=AERO_FRONT, smooth=3):
    """|force shift the lap demands| / |force shift available in that direction|, per segment."""
    rdot, v, a_y = yaw_demand(lap, smooth)
    need = iz * rdot / WHEELBASE
    lo, hi = headroom(v, a_y, c_l, aero_front)
    avail = np.where(need >= 0, hi, -lo)
    return np.minimum(np.abs(need) / np.maximum(avail, 1.0), RATIO_CAP)  # 1 N floor: no divide by 0


def yaw_share(lap, c_l, iz=IZ_EST, smooth=3):
    """The yaw force-shift a lap demands as a fraction of the tyres' total lateral grip budget
    mu*M*(G + c_l*v^2), per segment.

    This is the question step 0 actually asks -- is yaw a meaningful claim on the tyres? -- and
    it does not depend on how close the lap is to the limit or on the axle balance, unlike
    yaw_ratio, which collapses toward 0/0 wherever the point mass sits on the grip ceiling."""
    rdot, v, _ = yaw_demand(lap, smooth)
    need = iz * rdot / WHEELBASE
    return np.abs(need) / (MU * M * (G + c_l * v**2))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--track", default="suzuka")
    parser.add_argument("--skip-weave", action="store_true", help="skip the +-1 cm pinned solve")
    args = parser.parse_args()
    slug = args.track.lower()
    c_l = load_c_l(slug)

    loaders = {
        "racing line": load_racing_line,
        "fixed line": load_fixed_line,
        "reference lap (real car)": load_reference_lap,
    }
    if not args.skip_weave:
        loaders["weave (+-1 cm corridor)"] = load_weave_line
    laps = {}
    for name, load in loaders.items():
        try:
            laps[name] = load(slug)
        except (FileNotFoundError, RuntimeError, ValueError) as e:
            print(f"skipping {name}: {e}", file=sys.stderr)

    print(f"{slug}: c_l={c_l:.5f}\n")
    print("1) yaw demand as % of the total lateral grip budget (balance-independent)")
    for smooth in (1, 3):
        for iz_scale in (0.7, 1.0, 1.3):
            print(f"Iz x{iz_scale}  smooth {smooth}")
            for name, lap in laps.items():
                share = 100 * yaw_share(lap, c_l, IZ_EST * iz_scale, smooth)
                p50, p90, p99 = np.percentile(share, [50, 90, 99])
                print(f"  {name:26s} p50 {p50:5.2f}%  p90 {p90:5.2f}%  p99 {p99:5.2f}%  max {share.max():5.2f}%")

    print("\n2) demand / axle headroom -- the feasibility test. Balance-sensitive: a point mass on the")
    print("   grip ceiling leaves ~no spare force on the axle that saturates first, so read it as")
    print("   'where is the line already at the limit', not as a yaw cost. >1 = tyres could not supply it.")
    for aero_front in (0.40, AERO_FRONT, 0.50):
        print(f"Iz x1.0  aero_front {aero_front}  smooth 3")
        for name, lap in laps.items():
            ratio = yaw_ratio(lap, c_l, IZ_EST, aero_front, 3)
            p50, p90, p99 = np.percentile(ratio, [50, 90, 99])
            print(f"  {name:26s} p50 {p50:6.2f}  p90 {p90:6.2f}  p99 {p99:6.2f}  "
                  f"over 1: {100 * np.mean(ratio > 1):5.1f}%")


if __name__ == "__main__":
    main()
