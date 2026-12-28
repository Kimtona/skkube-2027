"""Synthetic tests only. No experimental/adjudicated WT geometry is implied."""
import tempfile
import unittest
from pathlib import Path
import numpy as np

from analysis.membrane_geometry.geometry import Plane, behind_surface, measure, rigid_fit
from analysis.membrane_geometry.evaluate import evaluate_manifest
from analysis.membrane_geometry.structures import load_atoms


def plane(p, n):
    return Plane(p, n)


class GeometryTests(unittest.TestCase):
    def test_lateral_offset(self):
        r = measure(plane([0, 0, 0], [0, 0, 1]), plane([0, 0, 140], [0, 0, -1]),
                    [0, 0, 0], [80, 0, 140])
        self.assertAlmostEqual(r["anchor_distance_A"], np.hypot(80, 140))
        self.assertAlmostEqual(r["parallel_plane_gap_A"], 140)
        self.assertAlmostEqual(r["opposing_normal_angle_deg"], 0)
        self.assertTrue(r["local_facing"])

    def test_same_direction_is_not_facing(self):
        r = measure(plane([0, 0, 0], [0, 0, 1]), plane([0, 0, 140], [0, 0, 1]),
                    [0, 0, 0], [0, 0, 140])
        self.assertFalse(r["local_facing"])
        self.assertIsNone(r["local_projected_gap_A"])

    def test_tilted_planes_do_not_have_unique_gap(self):
        r = measure(plane([0, 0, 0], [0, 0, 1]), plane([0, 0, 140], [0.5, 0, -np.sqrt(0.75)]),
                    [0, 0, 0], [0, 0, 140])
        self.assertAlmostEqual(r["opposing_normal_angle_deg"], 30)
        self.assertIsNone(r["parallel_plane_gap_A"])
        self.assertTrue(r["local_facing"])

    def test_inward_facing_check_rejects_reversed_location(self):
        r = measure(plane([0, 0, 0], [0, 0, 1]), plane([0, 0, -140], [0, 0, -1]),
                    [0, 0, 0], [0, 0, -140])
        self.assertFalse(r["local_facing"])
        self.assertLess(r["local_projected_gap_A"], 0)
        self.assertIsNone(r["parallel_plane_gap_A"])

    def test_kabsch_and_normal_transfer(self):
        x = np.array([[0, 0, 0], [2, 0, 0], [0, 3, 0], [0, 0, 4]])
        rotation = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
        y = x @ rotation.T + [4, 5, 6]
        fit = rigid_fit(x, y)
        self.assertAlmostEqual(fit.rmsd, 0, places=10)
        np.testing.assert_allclose(fit.rotation, rotation, atol=1e-10)
        np.testing.assert_allclose(fit.point([1, 0, 0]), [4, 6, 6], atol=1e-10)
        np.testing.assert_allclose(fit.direction([1, 0, 0]), [0, 1, 0], atol=1e-10)
        self.assertAlmostEqual(np.linalg.det(fit.rotation), 1)

    def test_collinear_fit_rejected(self):
        with self.assertRaises(ValueError):
            rigid_fit([[0, 0, 0], [1, 0, 0], [2, 0, 0]], [[0, 0, 1], [1, 0, 1], [2, 0, 1]])

    def test_half_space_diagnostic(self):
        r = behind_surface(plane([0, 0, 0], [0, 0, 1]), [[0, 0, -2], [0, 0, -0.1], [0, 0, 7]], 0.5)
        self.assertEqual(r["behind_surface_count"], 1)
        self.assertEqual(r["minimum_signed_height_A"], -2)

    def test_rotation_and_translation_invariance(self):
        b, t = plane([0, 0, 0], [0, 0, 1]), plane([0, 0, 140], [0, 0, -1])
        a, c = [0, 0, 0], [80, 0, 140]
        x = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
        rotation = np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]])
        transform = rigid_fit(x, x @ rotation.T + [10, 30, 40])
        pre, post = measure(b, t, a, c), measure(b.transformed(transform), t.transformed(transform), transform.point(a), transform.point(c))
        for metric in ("anchor_distance_A", "parallel_plane_gap_A", "local_projected_gap_A", "opposing_normal_angle_deg"):
            self.assertAlmostEqual(pre[metric], post[metric], places=6)


def pdb_text(chains):
    lines = []
    for chain, pts in chains.items():
        for i, (x, y, z) in enumerate(pts, 1):
            lines.append(f"ATOM  {len(lines)+1:5d}  CA  ALA {chain}{i:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00           C  ")
    return "\n".join(lines) + "\nEND\n"


def selector(chain, residue):
    return {"chain": chain, "residue": residue, "atom": "CA"}


class ManifestTests(unittest.TestCase):
    def test_full_synthetic_manifest(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            points = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 5]])
            (root/"reference.pdb").write_text(pdb_text({"R": points}))
            # The synthetic membrane planes have an exact 140 Å separation.
            t_points = points @ np.diag([1, -1, -1]) + [80, 0, 140]
            (root/"prediction.pdb").write_text(pdb_text({"B": points, "T": t_points}))
            def side(chain, inferred=False):
                return {"reference_file": "reference.pdb", "plane": {"point": [0,0,0], "outward_normal": [0,0,1], "source": "synthetic exact"},
                        "matches": [{"reference": selector("R", i), "predicted": selector(chain, i)} for i in range(1,5)],
                        "reference_anchor": selector("R", 1), "predicted_anchor": None if inferred else selector(chain, 1)}
            config = {"protocol_version": "synthetic-test", "surface_convention": "synthetic planes", "surface_tolerance_A": 0.01,
                      "samples": [{"sample_id": "synthetic", "prediction_file": "prediction.pdb", "prediction_provenance": "synthetic only",
                                   "extracellular_chains": ["B", "T"], "b_cell": side("B"), "t_cell": side("T", True)}]}
            report = evaluate_manifest(config, root)
            self.assertEqual(report["summary"]["n_samples"], 1)
            self.assertEqual(report["summary"]["n_local_gap_in_target_band"], 1)
            row = report["samples"][0]
            self.assertAlmostEqual(row["geometry"]["parallel_plane_gap_A"], 140)
            self.assertEqual(row["t_cell"]["anchor_mode"], "reference_transferred")
            self.assertEqual(row["half_space_diagnostics"]["b_surface"]["behind_surface_count"], 0)
            self.assertEqual(row["half_space_diagnostics"]["t_surface"]["behind_surface_count"], 0)
            self.assertEqual(len(row["prediction_sha256"]), 64)
            # Repeat atom correspondences must error, not silently reweight fit.
            config["samples"][0]["b_cell"]["matches"].append(config["samples"][0]["b_cell"]["matches"][0])
            with self.assertRaisesRegex(ValueError, "Duplicate"):
                evaluate_manifest(config, root)

    def test_multiple_models_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)/"ensemble.pdb"
            p.write_text("MODEL        1\n"+pdb_text({"A":[[0,0,0]]})+"ENDMDL\nMODEL        2\nENDMDL\n")
            with self.assertRaisesRegex(ValueError,"Multiple models"):
                load_atoms(p)


if __name__ == "__main__":
    unittest.main()
