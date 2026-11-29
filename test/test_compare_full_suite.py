"""Small synthetic suites exercise reporting without reading experiment runs."""
import importlib.util
import json
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np
import pandas as pd


MODULE_PATH = Path(__file__).resolve().parents[1] / "scripts" / "compare_full_suite.py"
SPEC = importlib.util.spec_from_file_location("compare_full_suite", MODULE_PATH)
comparison = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = comparison
SPEC.loader.exec_module(comparison)


class ComparisonTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.reference = self.root / "reference" / "paper"
        self.candidate = self.root / "candidate" / "exports"
        self.old_diagnostics = self.reference.parent / "diagnostics"
        self.new_diagnostics = self.candidate.parent / "diagnostics"
        for path in (self.reference, self.candidate, self.old_diagnostics, self.new_diagnostics):
            path.mkdir(parents=True)
        pd.DataFrame([
            (280.0, 0.0, "amoc_strength_sv", 15.0, "on"),
            (280.0, 0.0, "mean_convergence_time", 3.0, "on"),
            (280.0, 0.0, "local_resilience", 0.1, "on"),
        ], columns=["co2_ppm", "t_param", "measure", "value", "attractor"]).to_csv(
            self.reference / comparison.METRIC_FILES[0], index=False)
        pd.DataFrame([(280.0, 0.0, "mean_convergence_time", 2.0, "on")],
            columns=["co2_ppm", "t_param", "measure", "value", "attractor"]).to_csv(
                self.reference / comparison.METRIC_FILES[1], index=False)
        pd.DataFrame([("on", 0.0, 0.0, 15.0), ("off", 1.0, 1.0, -5.0)],
            columns=["state", "S_N", "S_T", "q"]).to_csv(self.reference / "attractors_280ppm.csv", index=False)
        pd.DataFrame([(x, y, 1 if x < 0 else 2) for x in (-0.2, 0.2) for y in (-0.2, 0.2)],
            columns=["S_N", "S_T", "basin_label"]).to_csv(self.reference / "basin_280ppm.csv", index=False)
        trajectories = []
        for trajectory_id, offset in comparison.EXPECTED_PERTURBATIONS.items():
            trajectories.append((trajectory_id, 0.0, *offset, 2.0))
            target = 0.0 if trajectory_id in (1, 3) else 1.0
            for time in (2900.0, 3000.0):
                trajectories.append((trajectory_id, time, target, target, 15.0 if target == 0 else -5.0))
        pd.DataFrame(trajectories, columns=["traj_id", "time", "S_N", "S_T", "q"]).to_csv(
            self.reference / "trajectories_280ppm.csv", index=False)
        for path in self.reference.glob("*.csv"):
            shutil.copy2(path, self.candidate / path.name)
        points = pd.DataFrame([
            (1, 280.0, 1, "on", 1, 0.0, 0.0, 15.0),
            (1, 280.0, 2, "off", 1, 1.0, 1.0, -5.0),
        ], columns=["step", "co2_ppm", "attractor_id", "state", "point_index", "S_N", "S_T", "q_sv"])
        points.to_csv(self.old_diagnostics / "raw_attractor_points.csv", index=False)
        for name in ("raw_attractor_points.csv", "refined_attractor_points.csv"):
            points.to_csv(self.new_diagnostics / name, index=False)
        pd.DataFrame([(True, "verified_stable_equilibrium"), (True, "verified_stable_equilibrium")],
            columns=["accepted", "reason"]).to_csv(self.new_diagnostics / "refinement_audit.csv", index=False)
        self.marker = self.candidate.parent / "completion.json"
        self.marker.write_text(json.dumps({"status": "complete", "stages_completed": 3,
            "run_id": "synthetic", "expected_export_csv_files": 5, "actual_export_csv_files": 5}))

    def compare(self):
        return comparison.compare_suite(self.reference, self.candidate, self.old_diagnostics,
            self.new_diagnostics, expected_csv_files=5)

    def test_equal_suite_and_report_serialization(self):
        report, tables = self.compare()
        self.assertTrue(report["equivalent_within_declared_tolerances"])
        self.assertEqual(report["byte_identical_files"], 5)
        self.assertEqual(report["metric_rows_exactly_changed"], 0)
        self.assertEqual(report["semantic_basin_flips"], 0)
        self.assertEqual(report["trajectory_classification_changes"], 0)
        output = self.root / "review"
        comparison.write_report(output, report, tables)
        self.assertTrue(json.loads((output / "comparison.json").read_text())["comparison_completed"])
        self.assertEqual(len(list(output.glob("*.csv"))), 6)
        self.assertEqual(pd.read_csv(output / "basin_label_changes.csv").shape, (0, 1))

    def test_incomplete_candidate_is_never_opened(self):
        self.marker.unlink()
        with mock.patch.object(comparison.pd, "read_csv", side_effect=AssertionError("Must not read candidate data")):
            with self.assertRaisesRegex(ValueError, "completion marker"):
                self.compare()
        self.marker.write_text(json.dumps({"status": "running"}))
        with mock.patch.object(comparison.pd, "read_csv", side_effect=AssertionError("Must not read candidate data")):
            with self.assertRaisesRegex(ValueError, "not certified complete"):
                self.compare()

    def test_reference_diagnostics_can_omit_state_and_transport(self):
        path = self.old_diagnostics / "raw_attractor_points.csv"
        frame = pd.read_csv(path).drop(columns=["state", "q_sv"])
        frame.to_csv(path, index=False)
        report, _ = self.compare()
        self.assertTrue(report["equivalent_within_declared_tolerances"])

    def test_metric_additions_and_small_true_changes_are_visible(self):
        path = self.candidate / comparison.METRIC_FILES[0]
        frame = pd.read_csv(path)
        frame.loc[frame.measure.eq("mean_convergence_time"), "value"] += 1e-12
        frame.loc[len(frame)] = [905.8, 2.235, "local_resilience", 0.0001569248, "on"]
        frame.to_csv(path, index=False)
        report, tables = self.compare()
        self.assertFalse(report["equivalent_within_declared_tolerances"])
        self.assertEqual(len(report["added_metric_rows"]), 1)
        self.assertEqual(report["added_metric_rows"][0]["co2_ppm"], 905.8)
        small = next(row for row in tables["metrics_comparison.csv"]
            if row["file"] == comparison.METRIC_FILES[0] and row["measure"] == "mean_convergence_time")
        self.assertTrue(small["exactly_changed"])
        self.assertFalse(small["beyond_tolerance"])
        self.assertGreater(small["delta_value"], 0)

    def test_basin_changes_report_shifted_grid_coordinates(self):
        path = self.candidate / "basin_280ppm.csv"
        frame = pd.read_csv(path)
        frame.loc[0, "basin_label"] = 2
        frame.S_N += 0.001
        frame.to_csv(path, index=False)
        report, tables = self.compare()
        self.assertEqual(report["semantic_basin_flips"], 1)
        self.assertFalse(report["equivalent_within_declared_tolerances"])
        change = tables["basin_label_changes.csv"][0]
        self.assertEqual(change["reference_state"], "on")
        self.assertEqual(change["candidate_state"], "off")
        self.assertAlmostEqual(change["candidate_S_N"] - change["reference_S_N"], 0.001)

    def test_attractor_id_renumbering_is_not_a_semantic_basin_flip(self):
        for name in ("raw_attractor_points.csv", "refined_attractor_points.csv"):
            path = self.new_diagnostics / name
            frame = pd.read_csv(path)
            frame.attractor_id = frame.attractor_id.map({1: 7, 2: 9})
            frame.to_csv(path, index=False)
        path = self.candidate / "basin_280ppm.csv"
        frame = pd.read_csv(path)
        frame.basin_label = frame.basin_label.map({1: 7, 2: 9})
        frame.to_csv(path, index=False)
        report, _ = self.compare()
        basin = next(row for row in report["files"] if row["category"] == "basins")
        self.assertEqual(basin["raw_label_flips"], 4)
        self.assertEqual(basin["semantic_label_flips"], 0)
        self.assertTrue(report["equivalent_within_declared_tolerances"])

    def test_trajectory_noise_is_counted_and_time_axis_changes_are_detected(self):
        path = self.candidate / "trajectories_280ppm.csv"
        frame = pd.read_csv(path)
        frame.loc[frame.traj_id.eq(1) & frame.time.eq(2900), "S_N"] += 1e-8
        frame.to_csv(path, index=False)
        report, tables = self.compare()
        row = next(row for row in tables["trajectories_comparison.csv"] if row["trajectory_id"] == 1)
        self.assertEqual(row["S_N_exactly_different_values"], 1)
        self.assertTrue(row["within_tolerance"])
        self.assertTrue(report["equivalent_within_declared_tolerances"])
        frame.loc[frame.traj_id.eq(1) & frame.time.eq(3000), "time"] = 3001
        frame.to_csv(path, index=False)
        report, tables = self.compare()
        row = next(row for row in tables["trajectories_comparison.csv"] if row["trajectory_id"] == 1)
        self.assertFalse(row["time_axis_identical"])
        self.assertFalse(report["equivalent_within_declared_tolerances"])

    def test_terminal_state_change_is_not_hidden_by_numeric_tolerance(self):
        path = self.candidate / "trajectories_280ppm.csv"
        frame = pd.read_csv(path)
        tail = frame.traj_id.eq(1) & frame.time.gt(0)
        frame.loc[tail, ["S_N", "S_T"]] = 1.0
        frame.loc[tail, "q"] = -5.0
        frame.to_csv(path, index=False)
        report, tables = self.compare()
        self.assertEqual(report["trajectory_classification_changes"], 1)
        row = next(row for row in tables["trajectories_comparison.csv"] if row["trajectory_id"] == 1)
        self.assertEqual(row["reference_terminal_window_state"], "on")
        self.assertEqual(row["candidate_terminal_window_state"], "off")

    def test_point_cloud_collapse_remains_a_reference_change(self):
        path = self.old_diagnostics / "raw_attractor_points.csv"
        frame = pd.read_csv(path)
        frame.loc[frame.state.eq("on"), "S_N"] = -0.001
        added = frame.loc[frame.state.eq("on")].copy()
        added.S_N, added.point_index = 0.001, 2
        frame = pd.concat([frame, added], ignore_index=True)
        frame.to_csv(path, index=False)
        frame.to_csv(self.new_diagnostics / "raw_attractor_points.csv", index=False)
        report, tables = self.compare()
        self.assertTrue(report["exports_equivalent_within_tolerance"])
        self.assertFalse(report["attractor_references_equivalent_within_tolerance"])
        row = next(row for row in tables["attractor_pointsets_comparison.csv"] if row["state"] == "on")
        self.assertEqual(row["old_raw_to_new_refined_reference_points"], 2)
        self.assertEqual(row["old_raw_to_new_refined_candidate_points"], 1)
        self.assertAlmostEqual(row["old_raw_to_new_refined_hausdorff_distance_g_per_kg"], 0.01)

    def test_nonfinite_and_zero_reference_values_are_not_suppressed(self):
        diff = comparison.numeric_difference([np.nan, np.inf, 0.0, 1.0], [1.0, np.inf, 1e-11, 1.0])
        self.assertEqual(diff["nonfinite_mismatches"], 1)
        self.assertEqual(diff["exactly_different_values"], 2)
        self.assertEqual(diff["changed_zero_reference_values"], 1)
        self.assertEqual(diff["values_beyond_tolerance"], 1)
        json.dumps(comparison.clean_json(diff), allow_nan=False)

    def test_duplicate_metric_keys_are_rejected(self):
        path = self.candidate / comparison.METRIC_FILES[0]
        frame = pd.read_csv(path)
        pd.concat([frame, frame.iloc[[0]]], ignore_index=True).to_csv(path, index=False)
        with self.assertRaisesRegex(ValueError, "Duplicate row keys"):
            self.compare()


if __name__ == "__main__":
    unittest.main()
