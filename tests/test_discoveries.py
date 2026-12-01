from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from discoveries import interval, mask
sys.path.insert(0, str(ROOT / "scripts"))
from discovery_audit import audit


class DiscoveryGroups(unittest.TestCase):
    def test_released_fixture_uses_common_subject_and_direction(self):
        result = audit(ROOT / "web/downloads/fixture-tables.zip")
        ids = [g for v in result["patterns"].values() for g in v["gene_ids"]]
        self.assertEqual(len(ids), len(set(ids)))
        self.assertEqual(len(ids) + len(result["unassessed_features"]), result["observed_features"])
        self.assertEqual(result["observed_features"], 216)

    def test_all_eight_disjoint_intersections(self):
        for expected in range(8):
            q = [.05 if expected & (1 << i) else .051 for i in range(3)]
            self.assertEqual(mask([1,1,1], q), expected)

    def test_common_universe_direction_and_magnitude(self):
        self.assertIsNone(mask([1,2,3], [.01,None,.1]))
        self.assertEqual(mask([1,-1,.5], [.01]*3, magnitude=1, direction="up"), 1)
        self.assertEqual(mask([1,-1,.5], [.01]*3, magnitude=1, direction="down"), 2)
        with self.assertRaises(ValueError):
            mask([float("inf"),1.,1.], [.1]*3)

    def test_pointwise_interval_clear_and_overlapping(self):
        r = interval(2,.5)
        self.assertAlmostEqual(r["lower"],1.020018007729973, places=12)
        self.assertAlmostEqual(r["upper"],2.979981992270027, places=12)
        self.assertEqual(r["classification"],"above")
        self.assertEqual(interval(-2,.5,margin=.8)["classification"],"below")
        self.assertEqual(interval(0,.1,margin=.4)["classification"],"inside")
        self.assertEqual(interval(.8,.5,margin=.8)["classification"],"overlaps")
        self.assertIsNone(interval(None,.5))
        with self.assertRaises(ValueError):
            interval(1,-1)
