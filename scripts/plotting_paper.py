"""
plotting_paper.py  –  AMOCBox 4-panel paper figure.

Reads data exported by amoc3box_export_paper_data.jl:
  data/paper/basin_{co2}ppm.csv
  data/paper/trajectories_{co2}ppm.csv
  data/paper/attractors_{co2}ppm.csv

Outputs: plots/amocbox_paper.png (+ .pdf) and the paper repository figures directory

The figure uses the shared model-figure grammar of amoc_plot_style.py, which
the Boussinesq, CLIMBER-X and PlaSim figures use as well.

Run from the AMOCBox submodule root or the project root:
    python scripts/plotting_paper.py
"""
from __future__ import annotations

import sys
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Path setup — find amoc_plot_style in the umbrella repo
# ---------------------------------------------------------------------------

SCRIPT_DIR  = Path(__file__).resolve().parent          # AMOCBox/scripts/
AMOC_BOX    = SCRIPT_DIR.parent                        # AMOCBox/
UMBRELLA    = AMOC_BOX.parent                          # AMOCResilience/
DATA_DIR    = AMOC_BOX / "data" / "paper"
PLOTS_DIR   = AMOC_BOX / "plots"

sys.path.insert(0, str(UMBRELLA))
from paper_figures import publish_paper_figure
from amoc_plot_style import (
    COL_ON, COL_OFF, BASIN_ON_FILL, BASIN_OFF_FILL, TRAJ_COLORS, BOX_PERTURBATIONS_PSU,
    make_paper_figure, co2_title, plot_amoc_timeseries, plot_equilibrium_level,
    plot_basin_map, plot_phase_trajectory, plot_neighbourhood, grid_extent,
    union_limits, finish_model_figure, save_paper_figure,
)


# ---------------------------------------------------------------------------
# Load data
# ---------------------------------------------------------------------------

SCENARIOS = [
    ("280ppm", 280),
    ("448ppm", 448),
]

# Model salinity units -> g/kg: 0 -> 35 g/kg, a step of 0.1 -> 1 g/kg.
PSU_OFFSET, PSU_PER_MODEL_UNIT = 35.0, 10.0
NEIGHBOURHOOD_PSU = 0.05     # = 0.005 model units
N_TRAJECTORIES = 4


def to_psu(values):
    return PSU_OFFSET + PSU_PER_MODEL_UNIT * np.asarray(values, dtype=float)


def load_scenario(scenario: str, data_dir: Path = DATA_DIR) -> dict | None:
    """Load all CSV data for one scenario. Returns None if files are missing."""
    basin_path = data_dir / f"basin_{scenario}.csv"
    traj_path  = data_dir / f"trajectories_{scenario}.csv"
    attr_path  = data_dir / f"attractors_{scenario}.csv"

    missing = [p for p in (basin_path, traj_path, attr_path) if not p.exists()]
    if missing:
        print(f"[{scenario}] Missing data files:")
        for p in missing:
            print(f"  {p}")
        return None

    return {
        "basin":      pd.read_csv(basin_path),
        "trajs":      pd.read_csv(traj_path),
        "attractors": pd.read_csv(attr_path),
    }


def check_initial_conditions(df_trajs: pd.DataFrame, on_psu, scenario: str) -> None:
    """The four exported trajectories must start at the paper perturbations."""
    for k, (d_north, d_trop) in enumerate(BOX_PERTURBATIONS_PSU, 1):
        start = df_trajs[df_trajs["traj_id"] == k].sort_values("time").iloc[0]
        offset = (to_psu(start["S_N"]) - on_psu[0], to_psu(start["S_T"]) - on_psu[1])
        if not np.allclose(offset, (d_north, d_trop), rtol=0, atol=1e-6):
            raise ValueError(
                f"[{scenario}] trajectory {k} starts at ({offset[0]:+.3f}, {offset[1]:+.3f}) g/kg "
                f"from the on state, not at the paper perturbation "
                f"({d_north:+.1f}, {d_trop:+.1f}) g/kg; re-export with amoc3box_export_paper_data.jl")


def basin_grid(df_basin: pd.DataFrame, on_centre) -> tuple:
    """Basin labels on the sampling grid, recoded to 0 = on basin, 1 = off basin."""
    sn_vals = np.sort(df_basin["S_N"].unique())
    st_vals = np.sort(df_basin["S_T"].unique())
    labels = np.full((len(sn_vals), len(st_vals)), np.nan)
    ix = np.searchsorted(sn_vals, df_basin["S_N"].to_numpy())
    iy = np.searchsorted(st_vals, df_basin["S_T"].to_numpy())
    labels[ix, iy] = df_basin["basin_label"].to_numpy(dtype=float)
    # The basin containing the grid cell nearest to the on attractor is "on".
    on_value = labels[np.argmin(np.abs(sn_vals - on_centre[0])),
                      np.argmin(np.abs(st_vals - on_centre[1]))]
    recoded = np.where(np.isnan(labels), np.nan, np.where(labels == on_value, 0.0, 1.0))
    return to_psu(sn_vals), to_psu(st_vals), recoded


# ---------------------------------------------------------------------------
# Main plotting
# ---------------------------------------------------------------------------

def main(data_dir: Path = DATA_DIR, output_dir: Path = PLOTS_DIR,
         publish: bool = True) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)

    data = {}
    for scenario, _ in SCENARIOS:
        d = load_scenario(scenario, data_dir)
        if d is None:
            print(
                f"\nRun amoc3box_export_paper_data.jl first to generate data "
                f"in {data_dir}."
            )
            sys.exit(1)
        data[scenario] = d

    fig, axes_top, axes_bottom = make_paper_figure()
    extents = []

    for col, (scenario, _) in enumerate(SCENARIOS):
        d        = data[scenario]
        df_trajs = d["trajs"]
        df_attr  = d["attractors"]
        ax_top, ax_bot = axes_top[col], axes_bottom[col]

        row_on  = df_attr[df_attr["state"] == "on"].iloc[0]
        row_off = df_attr[df_attr["state"] == "off"].iloc[0]
        on_model  = (float(row_on["S_N"]), float(row_on["S_T"]))
        on_psu    = tuple(to_psu(on_model))
        off_psu   = tuple(to_psu((float(row_off["S_N"]), float(row_off["S_T"]))))

        check_initial_conditions(df_trajs, on_psu, scenario)

        # ── Top: AMOC strength of the example trajectories ───────────────────
        plot_equilibrium_level(ax_top, float(row_on["q"]), COL_ON)
        plot_equilibrium_level(ax_top, float(row_off["q"]), COL_OFF)
        traj_ids = sorted(df_trajs["traj_id"].unique())[:N_TRAJECTORIES]
        for k, tid in enumerate(traj_ids):
            sub = df_trajs[df_trajs["traj_id"] == tid].sort_values("time")
            plot_amoc_timeseries(ax_top, sub["time"].to_numpy(), sub["q"].to_numpy(),
                                 TRAJ_COLORS[k])

        # ── Bottom: basins, trajectories and state neighbourhoods ───────────
        x, y, labels = basin_grid(d["basin"], on_model)
        plot_basin_map(ax_bot, x, y, labels, [BASIN_ON_FILL, BASIN_OFF_FILL])
        extents.append(grid_extent(x, y))
        for k, tid in enumerate(traj_ids):
            sub = df_trajs[df_trajs["traj_id"] == tid].sort_values("time")
            plot_phase_trajectory(ax_bot, to_psu(sub["S_N"]), to_psu(sub["S_T"]),
                                  TRAJ_COLORS[k])
        plot_neighbourhood(ax_bot, on_psu, NEIGHBOURHOOD_PSU, COL_ON)
        plot_neighbourhood(ax_bot, off_psu, NEIGHBOURHOOD_PSU, COL_OFF)

    xlim, ylim = union_limits(extents)
    finish_model_figure(
        fig, axes_top, axes_bottom,
        titles=[co2_title(ppm) for _, ppm in SCENARIOS],
        xlabel="North Atlantic salinity (g/kg)",
        ylabel="Tropical Atlantic salinity (g/kg)",
        states=[("On state", "on"), ("Off state", "off")],
        phase_xlim=xlim, phase_ylim=ylim,
    )

    out_path = output_dir / "amocbox_paper.png"
    save_paper_figure(fig, out_path)
    sources = [data_dir / f"{family}_{scenario}.csv"
               for scenario, _ in SCENARIOS
               for family in ("basin", "trajectories", "attractors")]
    experiment_path = data_dir / "provenance.json"
    experiment = json.loads(experiment_path.read_text()) if experiment_path.is_file() else {}
    if experiment_path.is_file():
        sources.append(experiment_path)
    sources.extend([Path(__file__), UMBRELLA / "amoc_plot_style.py"])
    out_path.with_suffix(".json").write_text(json.dumps({
        "experiment_run_id": experiment.get("run_id"),
        "package_versions": experiment.get("package_versions", {}),
        "experiment_provenance": str(experiment_path.resolve()) if experiment else None,
        "source_files_sha256": {str(path.resolve()): hashlib.sha256(path.read_bytes()).hexdigest()
                                for path in sources},
    }, indent=2) + "\n")
    if publish:
        publish_paper_figure(out_path)
    print(f"Figure saved: {out_path} (+ .pdf)")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=DATA_DIR)
    parser.add_argument("--output-dir", type=Path, default=PLOTS_DIR)
    parser.add_argument("--no-publish", action="store_true",
                        help="Render candidate results without updating the paper figure.")
    args = parser.parse_args()
    main(args.data_dir, args.output_dir, publish=not args.no_publish)
