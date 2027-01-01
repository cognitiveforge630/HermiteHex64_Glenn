import json
from types import SimpleNamespace
import unittest
import numpy as np

from experiments.quintic_regularization import regularization_expanded as diagnostic
from run_regularized import verify, REFERENCE, POINTS, CELLS


class Checks(unittest.TestCase):
    def test_zero_screen(self):
        mesh = SimpleNamespace(lo=np.zeros((1, 3)), h=np.ones((1, 3)))
        a = np.array([[0., 0., 50., -50.]])
        b = np.array([[.34, -.341, 51., -49.]])
        fields = {}
        diagnostic.update(fields, a, b, np.array([0]), mesh, np.zeros((4, 3)), 0)
        self.assertEqual(fields["eligible"], 4)
        self.assertEqual(fields["scales"]["17"]["failed"], 1)

    def test_evidence_and_incomplete_or_failed_report(self):
        ref = json.loads(REFERENCE.read_text(encoding="utf-8"))
        data = dict(scales=[0, 17], floors=[0], limit_pct=2,
                    components=diagnostic.NAMES, pairs={})
        for pair, cells in CELLS.items():
            grids = data["pairs"][pair] = {}
            for grid, points in POINTS.items():
                rows = {}
                for r in ref["results"]:
                    if r["pair"] == pair:
                        rows[r["qoi"]] = dict(samples=cells*points, eligible=cells*points,
                            scales={"17": dict(peak_pct=r[grid], failed=0, status="WITHIN")})
                grids[grid] = dict(cells=cells, points_per_cell=points, floors={"0": rows})
        verify(data, ref)
        row = rows["signed_xy"]
        row["scales"]["17"]["failed"] = 1
        with self.assertRaisesRegex(ValueError, "FAIL"):
            verify(data, ref)
        row["eligible"] -= 1
        with self.assertRaisesRegex(ValueError, "Invalid samples"):
            verify(data, ref)
