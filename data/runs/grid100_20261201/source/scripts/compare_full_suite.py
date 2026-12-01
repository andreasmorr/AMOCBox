"""Compare a completed AMOCBox suite with a preserved paper export.

This command is read-only with respect to both inputs. It refuses to inspect
candidate exports until their run's completion.json certifies all three stages.
It writes comparison.json and small CSV tables to a separate review directory.
Differences are reported even when they fall within the declared tolerances.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from collections import Counter
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
import pandas as pd


METRIC_FILES = ("resilience_vs_co2_boxmodel.csv", "resilience_vs_co2_boxmodel_T5000.csv")
POINT_COLUMNS = ("step", "co2_ppm", "attractor_id", "point_index", "S_N", "S_T")
EXPECTED_PERTURBATIONS = {1: (-0.16, 0.16), 2: (0.16, 0.16), 3: (-0.16, -0.16), 4: (0.16, -0.18)}


@dataclass(frozen=True)
class Tolerances:
    rtol: float = 1e-8
    atol: float = 1e-10
    trajectory_salinity_atol: float = 1e-7  # model units; multiply by ten for g/kg
    trajectory_q_atol: float = 1e-5        # Sv
    trajectory_rtol: float = 1e-8
    neighbourhood_radius: float = 0.005  # model units, 0.05 g/kg
    tail_years: float = 100.0


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def clean_json(value):
    if isinstance(value, dict):
        return {str(k): clean_json(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, np.ndarray)):
        return [clean_json(v) for v in value]
    if isinstance(value, np.generic):
        return clean_json(value.item())
    if isinstance(value, float) and not np.isfinite(value):
        return "NaN" if np.isnan(value) else ("Infinity" if value > 0 else "-Infinity")
    if isinstance(value, Path):
        return str(value)
    return value


def completion_guard(candidate_dir, expected_csv_files=146):
    """Read only the completion marker until its complete state is verified."""
    marker = Path(candidate_dir).parent / "completion.json"
    if not marker.is_file():
        raise ValueError(f"Candidate suite has no completion marker: {marker}")
    status = json.loads(marker.read_text())
    requirements = {
        "status": "complete", "stages_completed": 3,
        "expected_export_csv_files": expected_csv_files,
        "actual_export_csv_files": expected_csv_files,
    }
    for key, expected in requirements.items():
        if status.get(key) != expected:
            raise ValueError(f"Candidate suite is not certified complete: {key}={status.get(key)!r}")
    return status


def read_table(path, columns):
    frame = pd.read_csv(path, float_precision="round_trip")
    if list(frame.columns) != list(columns):
        raise ValueError(f"Unexpected columns in {path}: {list(frame.columns)}")
    return frame


def numeric_difference(reference, candidate, rtol=1e-8, atol=1e-10):
    a, b = np.asarray(reference, dtype=float), np.asarray(candidate, dtype=float)
    if a.shape != b.shape:
        raise ValueError("Numeric comparisons require aligned shapes")
    identical = (a == b) | (np.isnan(a) & np.isnan(b))
    close = np.isclose(b, a, rtol=rtol, atol=atol, equal_nan=True)
    finite = np.isfinite(a) & np.isfinite(b)
    delta = np.abs(b[finite] - a[finite])
    nonzero = finite & (a != 0)
    relative = np.abs((b[nonzero] - a[nonzero]) / a[nonzero])
    nonfinite_mismatches = int(np.count_nonzero(~finite & ~identical))
    return {
        "compared_values": int(a.size),
        "exactly_different_values": int(np.count_nonzero(~identical)),
        "values_beyond_tolerance": int(np.count_nonzero(~close)),
        "nonfinite_mismatches": nonfinite_mismatches,
        "max_absolute_difference": float("inf") if nonfinite_mismatches else float(np.max(delta, initial=0)),
        "max_relative_difference_nonzero_reference": float(np.max(relative, initial=0)),
        "changed_zero_reference_values": int(np.count_nonzero(finite & (a == 0) & ~identical)),
        "rtol": rtol, "atol": atol,
    }


def align_rows(frame, keys, name):
    if frame.duplicated(keys).any():
        raise ValueError(f"Duplicate row keys in {name}: {keys}")
    return frame.set_index(keys).sort_index()


def compare_table(reference, candidate, keys, columns, tolerances):
    a, b = align_rows(reference, keys, "reference"), align_rows(candidate, keys, "candidate")
    common = a.index.intersection(b.index)
    removed, added = a.index.difference(b.index), b.index.difference(a.index)
    stats = {column: numeric_difference(a.loc[common, column], b.loc[common, column], *tolerances[column])
             for column in columns}
    summary = {
        "reference_rows": len(a), "candidate_rows": len(b), "common_rows": len(common),
        "removed_rows": len(removed), "added_rows": len(added), "columns": stats,
        "exact_data_equal": not len(removed) and not len(added)
            and all(s["exactly_different_values"] == 0 for s in stats.values()),
        "within_tolerance": not len(removed) and not len(added)
            and all(s["values_beyond_tolerance"] == 0 for s in stats.values()),
    }
    return summary, a, b, common, removed, added


def row_records(file_name, a, b, common, removed, added, keys, columns, tolerances):
    rows = []
    for status, indexes in (("common", common), ("removed", removed), ("added", added)):
        for index in indexes:
            values = index if isinstance(index, tuple) else (index,)
            row = {"file": file_name, "row_status": status, **dict(zip(keys, values))}
            changed, beyond = False, status != "common"
            for column in columns:
                old = a.loc[index, column] if status != "added" else None
                new = b.loc[index, column] if status != "removed" else None
                row[f"reference_{column}"], row[f"candidate_{column}"] = old, new
                if status == "common":
                    diff = numeric_difference([old], [new], *tolerances[column])
                    row[f"delta_{column}"] = new - old if np.isfinite(old) and np.isfinite(new) else None
                    changed |= bool(diff["exactly_different_values"])
                    beyond |= bool(diff["values_beyond_tolerance"])
            row["exactly_changed"] = status != "common" or changed
            row["beyond_tolerance"] = beyond
            rows.append(row)
    return rows


def load_points(path):
    frame = pd.read_csv(path, float_precision="round_trip")
    if not set(POINT_COLUMNS).issubset(frame.columns):
        raise ValueError(f"Missing point-set columns in {path}")
    if frame.duplicated(["step", "attractor_id", "point_index"]).any():
        raise ValueError(f"Duplicate attractor points in {path}")
    if not np.isfinite(frame[["co2_ppm", "S_N", "S_T"]].to_numpy()).all():
        raise ValueError(f"Nonfinite attractor coordinates in {path}")
    return {(float(co2), int(label)): group.sort_values("point_index")[["S_N", "S_T"]].to_numpy()
            for (co2, label), group in frame.groupby(["co2_ppm", "attractor_id"])}


def semantic_mapping(points, exports, point_file=None):
    """Map numeric attractor IDs to on/off using exported centroid positions."""
    if point_file is not None:
        table = pd.read_csv(point_file, float_precision="round_trip")
        if "state" in table.columns:
            mapping = {}
            for (co2, label), group in table.groupby(["co2_ppm", "attractor_id"]):
                states = group["state"].unique()
                if len(states) != 1:
                    raise ValueError(f"Inconsistent state labels in {point_file}")
                mapping[(float(co2), int(label))] = str(states[0])
            if set(mapping) != set(points):
                raise ValueError("Point states do not cover every attractor")
            for co2 in {key[0] for key in points}:
                labels = [value for (level, _), value in mapping.items() if level == co2]
                if len(labels) != len(set(labels)):
                    raise ValueError(f"Multiple attractor IDs share a state label at {co2} ppm")
            return mapping
    mapping, global_labels = {}, {}
    for (co2, label), coordinates in points.items():
        path = Path(exports) / f"attractors_{round(co2)}ppm.csv"
        if not path.is_file():
            continue
        states = read_table(path, ("state", "S_N", "S_T", "q"))
        distance = np.linalg.norm(states[["S_N", "S_T"]].to_numpy() - coordinates.mean(axis=0), axis=1)
        state = str(states.iloc[int(np.argmin(distance))]["state"])
        mapping[(co2, label)] = state
        global_labels.setdefault(label, set()).add(state)
    for co2, label in points:
        if (co2, label) not in mapping:
            known = global_labels.get(label, set())
            mapping[(co2, label)] = next(iter(known)) if len(known) == 1 else f"id:{label}"
    for co2 in {key[0] for key in points}:
        labels = [value for (level, _), value in mapping.items() if level == co2]
        if len(labels) != len(set(labels)):
            raise ValueError(f"Ambiguous on/off matching at {co2} ppm; numeric IDs cannot be safely compared")
    return mapping


def points_by_state(points, mapping):
    return {(co2, mapping[(co2, label)]): coordinates for (co2, label), coordinates in points.items()}


def compare_point_sets(a, b, tolerance):
    if a is None or b is None:
        return {"reference_points": 0 if a is None else len(a), "candidate_points": 0 if b is None else len(b),
                "within_tolerance": False, "exact_data_equal": False, "hausdorff_distance_model": None}
    distances = np.linalg.norm(a[:, None, :] - b[None, :, :], axis=2)
    hausdorff = float(max(distances.min(axis=1).max(), distances.min(axis=0).max()))
    a_sorted, b_sorted = a[np.lexsort(a.T[::-1])], b[np.lexsort(b.T[::-1])]
    exact = a.shape == b.shape and np.array_equal(a_sorted, b_sorted)
    # Count changes remain explicit even when two nearly identical points coalesce.
    close = a.shape == b.shape and np.allclose(b_sorted, a_sorted, rtol=tolerance.rtol, atol=tolerance.atol)
    return {
        "reference_points": len(a), "candidate_points": len(b),
        "exact_data_equal": bool(exact), "within_tolerance": bool(close),
        "hausdorff_distance_model": hausdorff, "hausdorff_distance_g_per_kg": 10 * hausdorff,
        "centroid_shift_model": float(np.linalg.norm(b.mean(axis=0) - a.mean(axis=0))),
        "centroid_shift_g_per_kg": float(10 * np.linalg.norm(b.mean(axis=0) - a.mean(axis=0))),
    }


def reference_states(points, co2):
    return {state: coordinates for (level, state), coordinates in points.items() if level == co2}


def classify_tail(trajectory, states, tolerance):
    last_time = trajectory["time"].max()
    tail = trajectory[trajectory["time"] >= last_time - tolerance.tail_years]
    distances = {}
    for state, points in states.items():
        distances[state] = np.linalg.norm(tail[["S_N", "S_T"]].to_numpy()[:, None, :] - points[None, :, :], axis=2).min(axis=1)
    in_tail = [state for state, d in distances.items() if np.all(d < tolerance.neighbourhood_radius)]
    in_endpoint = [state for state, d in distances.items() if d[-1] < tolerance.neighbourhood_radius]
    label = lambda selected: selected[0] if len(selected) == 1 else ("ambiguous" if selected else "outside_reference_neighbourhood")
    return {
        "terminal_window_state": label(in_tail), "endpoint_state": label(in_endpoint),
        "tail_start_year": float(tail["time"].min()), "tail_end_year": float(last_time),
        "tail_mean_q_Sv": float(tail["q"].mean()), "endpoint_q_Sv": float(tail.iloc[-1]["q"]),
        "maximum_tail_distances_model": {state: float(d.max()) for state, d in distances.items()},
        "endpoint_distances_model": {state: float(d[-1]) for state, d in distances.items()},
    }


def compare_basins(reference, candidate, reference_labels, candidate_labels, tolerance):
    frames, shapes = [], []
    for name, frame in (("reference", reference), ("candidate", candidate)):
        labels = frame["basin_label"].to_numpy(dtype=float)
        if not np.isfinite(labels).all() or np.any(labels != np.floor(labels)):
            raise ValueError(f"{name} basin labels must be finite integers")
        if frame.duplicated(["S_N", "S_T"]).any():
            raise ValueError(f"Duplicate {name} basin coordinates")
        shape = (frame["S_N"].nunique(), frame["S_T"].nunique())
        if shape[0] * shape[1] != len(frame):
            raise ValueError(f"{name} basin grid is not a complete rectangular grid")
        frames.append(frame.sort_values(["S_N", "S_T"]).reset_index(drop=True))
        shapes.append(shape)
    a, b = frames
    label = lambda value, lookup: "not_returned" if int(value) == -1 else lookup.get(int(value), f"id:{int(value)}")
    old_labels = [label(x, reference_labels) for x in a.basin_label]
    new_labels = [label(x, candidate_labels) for x in b.basin_label]
    result = {"reference_rows": len(a), "candidate_rows": len(b), "reference_grid_shape": shapes[0],
              "candidate_grid_shape": shapes[1], "reference_counts": dict(Counter(old_labels)),
              "candidate_counts": dict(Counter(new_labels)), "reference_raw_label_counts": dict(Counter(a.basin_label)),
              "candidate_raw_label_counts": dict(Counter(b.basin_label)), "grid_index_comparison": True,
              "alignment_note": "Same ordered grid cell; physical salinity positions may differ when the reference centre moves."}
    if shapes[0] != shapes[1]:
        result.update(within_tolerance=False, exact_data_equal=False, semantic_label_flips=None, raw_label_flips=None, columns={})
        return result, []
    stats = {column: numeric_difference(a[column], b[column], tolerance.rtol, tolerance.atol) for column in ("S_N", "S_T")}
    flipped = np.asarray(old_labels) != np.asarray(new_labels)
    raw_flipped = a.basin_label.to_numpy() != b.basin_label.to_numpy()
    result.update(columns=stats, semantic_label_flips=int(flipped.sum()), raw_label_flips=int(raw_flipped.sum()),
                  exact_data_equal=not raw_flipped.any() and all(s["exactly_different_values"] == 0 for s in stats.values()),
                  within_tolerance=not flipped.any() and all(s["values_beyond_tolerance"] == 0 for s in stats.values()))
    changes = []
    for index in np.flatnonzero(flipped | raw_flipped):
        changes.append({"grid_north_index": int(index // shapes[0][1]), "grid_tropical_index": int(index % shapes[0][1]),
                        "reference_state": old_labels[index], "candidate_state": new_labels[index],
                        "reference_label": int(a.iloc[index].basin_label), "candidate_label": int(b.iloc[index].basin_label),
                        "reference_S_N": a.iloc[index].S_N, "reference_S_T": a.iloc[index].S_T,
                        "candidate_S_N": b.iloc[index].S_N, "candidate_S_T": b.iloc[index].S_T,
                        "semantic_change": bool(flipped[index])})
    return result, changes


def compare_suite(reference_dir, candidate_dir, reference_diagnostics, candidate_diagnostics,
                  tolerance=Tolerances(), expected_csv_files=146):
    reference_dir, candidate_dir = Path(reference_dir), Path(candidate_dir)
    completion = completion_guard(candidate_dir, expected_csv_files)
    reference_files = {p.name for p in reference_dir.glob("*.csv")}
    candidate_files = {p.name for p in candidate_dir.glob("*.csv")}
    if len(reference_files) != expected_csv_files or len(candidate_files) != expected_csv_files:
        raise ValueError(f"CSV completeness mismatch: reference={len(reference_files)}, candidate={len(candidate_files)}, expected={expected_csv_files}")
    if reference_files != candidate_files:
        raise ValueError(f"Export names changed: removed={sorted(reference_files-candidate_files)}, added={sorted(candidate_files-reference_files)}")
    for prefix in ("basin_", "trajectories_", "attractors_"):
        tags = {name[len(prefix):] for name in reference_files if name.startswith(prefix)}
        if prefix == "basin_":
            required_tags = tags
        elif tags != required_tags:
            raise ValueError("Incomplete basin/trajectory/attractor export triplets")
    if len(required_tags) * 3 + len(METRIC_FILES) != expected_csv_files or not set(METRIC_FILES).issubset(reference_files):
        raise ValueError("Unexpected CSV files in the suite")

    reference_diagnostics, candidate_diagnostics = Path(reference_diagnostics), Path(candidate_diagnostics)
    old_raw = load_points(reference_diagnostics / "raw_attractor_points.csv")
    new_raw = load_points(candidate_diagnostics / "raw_attractor_points.csv")
    new_refined = load_points(candidate_diagnostics / "refined_attractor_points.csv")
    old_map = semantic_mapping(old_raw, reference_dir, reference_diagnostics / "raw_attractor_points.csv")
    new_map = semantic_mapping(new_refined, candidate_dir, candidate_diagnostics / "refined_attractor_points.csv")
    # Every raw ID must survive into the refined reference at the same CO2 level.
    if set(new_raw) != set(new_refined):
        raise ValueError("Raw and refined candidate attractor IDs/levels differ")
    old_states = points_by_state(old_raw, old_map)
    new_raw_states = points_by_state(new_raw, new_map)
    new_states = points_by_state(new_refined, new_map)
    co2_for_tag = {f"{round(co2)}ppm.csv": co2 for co2, _ in old_states}
    point_rows = []
    for co2, state in sorted(set(old_states) | set(new_states)):
        row = {"co2_ppm": co2, "state": state}
        for label, a, b in (
            ("old_raw_to_new_raw", old_states.get((co2, state)), new_raw_states.get((co2, state))),
            ("old_raw_to_new_refined", old_states.get((co2, state)), new_states.get((co2, state))),
            ("new_raw_to_refined", new_raw_states.get((co2, state)), new_states.get((co2, state))),
        ):
            row.update({f"{label}_{key}": value for key, value in compare_point_sets(a, b, tolerance).items()})
        point_rows.append(row)

    files, metric_rows, attractor_rows, trajectory_rows, basin_changes = [], [], [], [], []
    numeric_tol = {column: (tolerance.rtol, tolerance.atol) for column in ("value", "t_param", "S_N", "S_T", "q")}
    for name in sorted(reference_files):
        a_path, b_path = reference_dir / name, candidate_dir / name
        report = {"file": name, "reference_sha256": sha256(a_path), "candidate_sha256": sha256(b_path)}
        report["bytes_equal"] = report["reference_sha256"] == report["candidate_sha256"]
        if name in METRIC_FILES:
            keys, columns = ["co2_ppm", "measure", "attractor"], ["t_param", "value"]
            a = read_table(a_path, ("co2_ppm", "t_param", "measure", "value", "attractor"))
            b = read_table(b_path, a.columns)
            comparison = compare_table(a, b, keys, columns, numeric_tol)
            report.update(category="metrics", **comparison[0])
            metric_rows.extend(row_records(name, *comparison[1:], keys, columns, numeric_tol))
        elif name.startswith("attractors_"):
            a = read_table(a_path, ("state", "S_N", "S_T", "q"))
            b = read_table(b_path, a.columns)
            comparison = compare_table(a, b, ["state"], ["S_N", "S_T", "q"], numeric_tol)
            report.update(category="attractors", **comparison[0])
            attractor_rows.extend(row_records(name, *comparison[1:], ["state"], ["S_N", "S_T", "q"], numeric_tol))
        elif name.startswith("basin_"):
            co2 = co2_for_tag[name[len("basin_"):]]
            a = read_table(a_path, ("S_N", "S_T", "basin_label"))
            b = read_table(b_path, a.columns)
            a_labels = {label: state for (level, label), state in old_map.items() if level == co2}
            b_labels = {label: state for (level, label), state in new_map.items() if level == co2}
            comparison, changes = compare_basins(a, b, a_labels, b_labels, tolerance)
            report.update(category="basins", co2_ppm=co2, **comparison)
            basin_changes.extend({"file": name, "co2_ppm": co2, **row} for row in changes)
        else:
            co2 = co2_for_tag[name[len("trajectories_"):]]
            a = read_table(a_path, ("traj_id", "time", "S_N", "S_T", "q"))
            b = read_table(b_path, a.columns)
            trajectory_tol = {column: (tolerance.trajectory_rtol, tolerance.trajectory_salinity_atol)
                              for column in ("S_N", "S_T")}
            trajectory_tol["q"] = (tolerance.trajectory_rtol, tolerance.trajectory_q_atol)
            comparison = compare_table(a, b, ["traj_id", "time"], ["S_N", "S_T", "q"], trajectory_tol)
            report.update(category="trajectories", co2_ppm=co2, **comparison[0])
            for trajectory_id in sorted(set(a.traj_id) | set(b.traj_id)):
                old = a[a.traj_id == trajectory_id].sort_values("time")
                new = b[b.traj_id == trajectory_id].sort_values("time")
                if old.empty or new.empty:
                    trajectory_rows.append({"file": name, "co2_ppm": co2, "trajectory_id": trajectory_id,
                                            "row_status": "added" if old.empty else "removed"})
                    continue
                detail = compare_table(old, new, ["time"], ["S_N", "S_T", "q"], trajectory_tol)[0]
                row = {"file": name, "co2_ppm": co2, "trajectory_id": trajectory_id, "row_status": "common",
                       "time_axis_identical": np.array_equal(old.time.to_numpy(), new.time.to_numpy()),
                       "reference_time_start": old.time.min(), "reference_time_end": old.time.max(),
                       "candidate_time_start": new.time.min(), "candidate_time_end": new.time.max(),
                       "reference_samples": len(old), "candidate_samples": len(new),
                       "within_tolerance": detail["within_tolerance"]}
                for column, stats in detail["columns"].items():
                    row.update({f"{column}_{key}": value for key, value in stats.items()})
                old_tail = classify_tail(old, reference_states(old_states, co2), tolerance)
                new_tail = classify_tail(new, reference_states(new_states, co2), tolerance)
                for label, tail in (("reference", old_tail), ("candidate", new_tail)):
                    row.update({f"{label}_{key}": value for key, value in tail.items()})
                row["terminal_classification_changed"] = any(old_tail[key] != new_tail[key]
                    for key in ("terminal_window_state", "endpoint_state"))
                for label, frame, states in (("reference", old, old_states), ("candidate", new, new_states)):
                    centre = states[(co2, "on")].mean(axis=0)
                    perturbation = frame.iloc[0][["S_N", "S_T"]].to_numpy(dtype=float) - centre
                    row[f"{label}_initial_offset_S_N"] = perturbation[0]
                    row[f"{label}_initial_offset_S_T"] = perturbation[1]
                    expected = EXPECTED_PERTURBATIONS.get(int(trajectory_id))
                    row[f"{label}_initial_offset_matches_paper"] = expected is not None and np.allclose(perturbation, expected, rtol=0, atol=tolerance.atol)
                if row["terminal_classification_changed"] or not row["candidate_initial_offset_matches_paper"]:
                    report["within_tolerance"] = False
                trajectory_rows.append(row)
        files.append(report)

    audit_path = candidate_diagnostics / "refinement_audit.csv"
    audit = pd.read_csv(audit_path, float_precision="round_trip")
    accepted = audit["accepted"].astype(str).str.lower().eq("true")
    equivalent_exports = all(item["within_tolerance"] for item in files)
    equivalent_references = all(row["old_raw_to_new_refined_within_tolerance"] for row in point_rows)
    summary = {
        "comparison_completed": True,
        "comparison_script_sha256": sha256(__file__),
        "reference_directory": str(reference_dir.resolve()), "candidate_directory": str(candidate_dir.resolve()),
        "completion_marker": completion, "tolerances": asdict(tolerance),
        "diagnostic_files_sha256": {str(path.resolve()): sha256(path) for path in (
            reference_diagnostics / "raw_attractor_points.csv",
            candidate_diagnostics / "raw_attractor_points.csv",
            candidate_diagnostics / "refined_attractor_points.csv", audit_path)},
        "units": {"S_N": "model salinity unit (multiply differences by 10 for g/kg)", "S_T": "model salinity unit (multiply differences by 10 for g/kg)", "q": "Sv", "time": "years"},
        "metric_units": {"amoc_strength_sv": "Sv", "characteristic_return_time": "years",
                         "local_resilience": "year^-1", "mean_convergence_time": "years",
                         "basin_stability": "fraction", "minimal_critical_shock_magnitude": "model salinity unit (multiply by 10 for g/kg)"},
        "notes": [
            "All exactly nonzero numerical differences remain counted, including differences within tolerance.",
            "Basin flips compare ordered grid cells; shifted attractor centres change their physical coordinates.",
            f"Trajectory classifications are endpoint/last-{tolerance.tail_years:g}-year neighbourhood diagnostics, not claims of asymptotic convergence.",
            "Reference-removal decisions must consider the complete report; this script never deletes or promotes results.",
        ],
        "files_compared": len(files), "byte_identical_files": sum(item["bytes_equal"] for item in files),
        "exact_data_equal_files": sum(item["exact_data_equal"] for item in files),
        "files_with_changes_beyond_tolerance": [item["file"] for item in files if not item["within_tolerance"]],
        "exports_equivalent_within_tolerance": equivalent_exports,
        "attractor_references_equivalent_within_tolerance": equivalent_references,
        "equivalent_within_declared_tolerances": equivalent_exports and equivalent_references,
        "metric_rows_exactly_changed": sum(row["exactly_changed"] for row in metric_rows),
        "metric_rows_beyond_tolerance": sum(row["beyond_tolerance"] for row in metric_rows),
        "added_metric_rows": [row for row in metric_rows if row["row_status"] == "added"],
        "removed_metric_rows": [row for row in metric_rows if row["row_status"] == "removed"],
        "semantic_basin_flips": sum(item.get("semantic_label_flips", 0) or 0 for item in files),
        "trajectory_classification_changes": sum(row.get("terminal_classification_changed", False) for row in trajectory_rows),
        "refinement": {"records": len(audit), "accepted": int(accepted.sum()),
                       "rejection_reasons": dict(Counter(audit.loc[~accepted, "reason"])),
                       "audit_sha256": sha256(audit_path)},
        "files": files,
    }
    tables = {"metrics_comparison.csv": metric_rows, "attractors_comparison.csv": attractor_rows,
              "trajectories_comparison.csv": trajectory_rows, "basin_label_changes.csv": basin_changes,
              "attractor_pointsets_comparison.csv": point_rows}
    return clean_json(summary), tables


def write_report(output_dir, summary, tables):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "comparison.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    file_rows = []
    for item in summary["files"]:
        row = {key: value for key, value in item.items() if not isinstance(value, (list, dict))}
        for column, stats in item.get("columns", {}).items():
            row.update({f"{column}_{key}": value for key, value in stats.items()})
        file_rows.append(row)
    tables = {**tables, "files_comparison.csv": file_rows}
    for name, rows in tables.items():
        serializable = [{key: json.dumps(clean_json(value), sort_keys=True) if isinstance(value, (dict, list))
                         else clean_json(value) for key, value in row.items()} for row in rows]
        # Empty change tables still have a useful, valid header.
        pd.DataFrame(serializable if serializable else [], columns=None if serializable else ["file"]).to_csv(output_dir / name, index=False)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-dir", type=Path, required=True)
    parser.add_argument("--candidate-dir", type=Path, required=True)
    parser.add_argument("--reference-diagnostics", type=Path, required=True)
    parser.add_argument("--candidate-diagnostics", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--rtol", type=float, default=1e-8)
    parser.add_argument("--atol", type=float, default=1e-10)
    parser.add_argument("--trajectory-salinity-atol", type=float, default=1e-7)
    parser.add_argument("--trajectory-q-atol", type=float, default=1e-5)
    args = parser.parse_args(argv)
    for source in (args.reference_dir, args.candidate_dir, args.reference_diagnostics, args.candidate_diagnostics):
        if args.output_dir.resolve() == source.resolve() or source.resolve() in args.output_dir.resolve().parents:
            parser.error("The comparison output directory must be separate from all input directories")
    tolerance = Tolerances(rtol=args.rtol, atol=args.atol,
        trajectory_salinity_atol=args.trajectory_salinity_atol, trajectory_q_atol=args.trajectory_q_atol)
    if any(value < 0 or not np.isfinite(value) for value in asdict(tolerance).values()):
        parser.error("Tolerances must be finite and nonnegative")
    try:
        summary, tables = compare_suite(args.reference_dir, args.candidate_dir,
            args.reference_diagnostics, args.candidate_diagnostics, tolerance)
    except (ValueError, KeyError, OSError) as error:
        parser.error(str(error))
    write_report(args.output_dir, summary, tables)
    print(f"Compared {summary['files_compared']} CSV files. Equivalent within declared tolerances: "
          f"{summary['equivalent_within_declared_tolerances']}. Report: {args.output_dir / 'comparison.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
