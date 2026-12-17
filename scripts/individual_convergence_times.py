"""Per-initial-condition convergence times of the 3-box model (SI figure).

The Julia sweep keeps only aggregate convergence statistics. This driver runs
scripts/individual_convergence_times.c for the 48 on-state CO2 levels of the
authoritative run (data/runs/grid100_basins_20261201), on the same refined
fixed points and the same 100 x 100 grid, and checks the result against that run:

  * the basin label of every grid point against data/paper/basin_<CO2>ppm.csv;
  * basin fraction and mean convergence time against
    data/paper/resilience_vs_co2_boxmodel.csv and ..._T5000.csv;
  * median and maximal convergence time against the Attractors.jl measures in
    the JLD2 caches (read with h5py when available).

Writes data/derived/individual_convergence_times_grid100.npz and a JSON report.

    python AMOCBox/scripts/individual_convergence_times.py
"""
from __future__ import annotations

import argparse
import glob
import hashlib
import json
import os
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RUN = ROOT / "data/runs/grid100_basins_20261201"
PAPER = ROOT / "data/paper"
OUT = ROOT / "data/derived/individual_convergence_times_grid100.npz"
SOURCE = Path(__file__).with_suffix(".c")
CUTOFF = 100_000
FINITE_HORIZON = 5_000
GRID, DELTA = 100, 0.2


def sha(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def build() -> Path:
    exe = Path(tempfile.gettempdir()) / "amocbox_individual_convergence_times_kernel"
    subprocess.run(["gcc", "-O3", "-march=native", "-fopenmp", "-o", str(exe), str(SOURCE), "-lm"],
                   check=True)
    return exe


def steps() -> pd.DataFrame:
    points = pd.read_csv(RUN / "diagnostics/refined_attractor_points.csv")
    if points.groupby(["step", "state"]).size().max() != 1:
        raise ValueError("Expected single refined points per attractor")
    wide = points.pivot(index="step", columns="state", values=["S_N", "S_T"]).dropna()
    wide.columns = [f"{state}_{var}" for var, state in wide.columns]
    wide["co2_ppm"] = points.groupby("step").co2_ppm.first().loc[wide.index]
    metrics = pd.read_csv(PAPER / "resilience_vs_co2_boxmodel.csv")
    t_of_co2 = metrics.drop_duplicates("co2_ppm").set_index("co2_ppm").t_param
    wide["t_param"] = [float(t_of_co2.loc[np.isclose(t_of_co2.index, c)].iloc[0]) for c in wide.co2_ppm]
    return wide.reset_index()


def julia_measures(cache_dir: Path):
    """Median and maximal convergence time of the on-state per step, if readable."""
    try:
        import h5py
    except ImportError:
        return None
    path = glob.glob(str(cache_dir / "*.jld2"))[0]
    h = h5py.File(path, "r")

    def deref(x):
        if isinstance(x, h5py.Reference):
            return deref(h[x][()])
        if isinstance(x, np.void) or (isinstance(x, np.ndarray) and x.dtype.names):
            return {n: deref(x[n]) for n in x.dtype.names}
        if isinstance(x, np.ndarray) and x.dtype == object:
            return [deref(v) for v in x]
        return x.decode() if isinstance(x, bytes) else x

    kv = deref(h["nls_measures"][()])["kvvec"]
    measures = {pair["first"]: pair["second"] for pair in kv}
    out = {}
    for name in ("median_convergence_time", "maximal_convergence_time", "basin_stability"):
        out[name] = [dict(zip(np.atleast_1d(d["kvvec"]["first"]).tolist(),
                              np.atleast_1d(d["kvvec"]["second"]).tolist())) for d in measures[name]]
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-seconds", type=float, default=None,
                        help="Stop after this wall time; finished levels are cached and a rerun resumes")
    args = parser.parse_args()
    table = steps()
    exe = build()
    env = dict(os.environ, OMP_NUM_THREADS=os.environ.get("OMP_NUM_THREADS", str(os.cpu_count())))
    cache = Path(tempfile.gettempdir()) / "amocbox_individual_convergence_times_cache"
    cache.mkdir(exist_ok=True)
    source_hash = sha(SOURCE)[:16]
    start, results = time.time(), []
    for r in table.itertuples():
        line = (f"{r.t_param!r} {float(r.on_S_N)!r} {float(r.on_S_T)!r} {float(r.off_S_N)!r} "
                f"{float(r.off_S_T)!r} {CUTOFF}\n")
        key = hashlib.sha256((source_hash + line).encode()).hexdigest()[:20]
        path = cache / f"{key}.npy"
        if not path.exists():
            if args.max_seconds is not None and time.time() - start > args.max_seconds:
                sys.exit(f"Time budget reached after {len(results)} levels; rerun to continue.")
            raw = subprocess.run([str(exe)], input=line.encode(), capture_output=True, check=True,
                                 env=env).stdout
            np.save(path, np.frombuffer(raw, dtype=np.int32).reshape(2, GRID * GRID))
            print(f"{float(r.co2_ppm):8.2f} ppm done ({time.time() - start:5.0f} s)", flush=True)
        results.append(np.load(path))
    data = np.stack(results)
    labels, times = data[:, 0, :].copy(), data[:, 1, :].copy()

    # ── Checks against the Julia run ──
    metrics = pd.read_csv(PAPER / "resilience_vs_co2_boxmodel.csv")
    finite = pd.read_csv(PAPER / f"resilience_vs_co2_boxmodel_T{FINITE_HORIZON}.csv")
    med = julia_measures(RUN / "cache/co2_continuation")
    med_finite = julia_measures(RUN / "cache/co2_continuation_finite_horizon")
    axis = np.linspace(-DELTA, DELTA, GRID)
    report = []
    for k, r in enumerate(table.itertuples()):
        c = float(r.co2_ppm)
        tag = f"{c:.0f}" if abs(c - round(c)) < 1e-9 else f"{round(c):.0f}"
        basin = pd.read_csv(PAPER / f"basin_{tag}ppm.csv")
        # Grid points of this kernel: S_N fastest; match the CSV by coordinates.
        sn = float(r.on_S_N) + np.tile(axis, GRID)
        st = float(r.on_S_T) + np.repeat(axis, GRID)
        ix = np.rint((basin.S_N.to_numpy() - float(r.on_S_N) + DELTA) / (2 * DELTA) * (GRID - 1)).astype(int)
        iy = np.rint((basin.S_T.to_numpy() - float(r.on_S_T) + DELTA) / (2 * DELTA) * (GRID - 1)).astype(int)
        kernel_labels = labels[k][iy * GRID + ix]
        if not (np.allclose(sn[iy * GRID + ix], basin.S_N) and np.allclose(st[iy * GRID + ix], basin.S_T)):
            raise ValueError(f"Grid mismatch at {c} ppm")
        mismatches = int(np.sum(kernel_labels != basin.basin_label.to_numpy()))
        on = labels[k] == 1
        on5 = on & (times[k] <= FINITE_HORIZON)
        row = dict(co2_ppm=c, t_param=r.t_param, n_on=int(on.sum()), label_mismatches=mismatches,
                   mean=float(times[k][on].mean()), median=float(np.median(times[k][on])),
                   max=int(times[k][on].max()),
                   n_on_T5000=int(on5.sum()), mean_T5000=float(times[k][on5].mean()) if on5.any() else None)
        sel = lambda df, m: df[(df.measure == m) & np.isclose(df.co2_ppm, c)].value
        row["julia_mean"] = float(sel(metrics, "mean_convergence_time").iloc[0])
        row["julia_basin_fraction"] = float(sel(metrics, "basin_stability").iloc[0])
        v5 = sel(finite, "mean_convergence_time")
        row["julia_mean_T5000"] = float(v5.iloc[0]) if len(v5) and np.isfinite(v5.iloc[0]) else None
        if med is not None:
            row["julia_median"] = med["median_convergence_time"][int(r.step) - 1].get(1)
            row["julia_max"] = med["maximal_convergence_time"][int(r.step) - 1].get(1)
        report.append(row)
    rep = pd.DataFrame(report)
    rep["mean_rel_diff"] = rep["mean"] / rep.julia_mean - 1
    rep["basin_diff"] = rep.n_on / GRID**2 - rep.julia_basin_fraction
    print(rep[["co2_ppm", "n_on", "label_mismatches", "basin_diff", "mean", "julia_mean", "mean_rel_diff",
               "median", "julia_median", "max", "julia_max", "mean_T5000", "julia_mean_T5000"]]
          .to_string(float_format=lambda v: f"{v:.6g}"))

    OUT.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(OUT, co2_ppm=table.co2_ppm.to_numpy(float), t_param=table.t_param.to_numpy(float),
                        on_point=table[["on_S_N", "on_S_T"]].to_numpy(float),
                        off_point=table[["off_S_N", "off_S_T"]].to_numpy(float),
                        labels=labels.astype(np.int8), times_yr=times,
                        grid_offsets_model_units=axis)
    meta = dict(
        generated_at_utc=datetime.now(timezone.utc).isoformat(),
        description=("Per-initial-condition convergence times (years) and labels (1 on, 2 off, -1 none "
                     f"within {CUTOFF} yr) on the 100 x 100 grid, index = iy * 100 + ix with S_N fastest."),
        cutoff_years=CUTOFF, finite_horizon_years=FINITE_HORIZON, epsilon_model_units=0.005,
        integrator="RK4, h = 1/8 yr, 64 substeps across q = 0; annual proximity checks",
        sources_sha256={str(p.relative_to(ROOT)): sha(p) for p in (
            SOURCE, Path(__file__), RUN / "diagnostics/refined_attractor_points.csv",
            PAPER / "resilience_vs_co2_boxmodel.csv", PAPER / f"resilience_vs_co2_boxmodel_T{FINITE_HORIZON}.csv")},
        output_sha256=sha(OUT),
        checks=json.loads(rep.to_json(orient="records")),
        max_abs_mean_rel_diff=float(rep.mean_rel_diff.abs().max()),
        total_label_mismatches=int(rep.label_mismatches.sum()),
    )
    OUT.with_suffix(".json").write_text(json.dumps(meta, indent=1) + "\n")
    print("max |rel. mean diff|:", meta["max_abs_mean_rel_diff"], " label mismatches:",
          meta["total_label_mismatches"])


if __name__ == "__main__":
    main()
