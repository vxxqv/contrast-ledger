"""Check the one-sided enrichment test against a small urn enumerated without probabilities."""

from itertools import combinations
from math import comb
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from gene_sets import analyze, bh, hypergeom_tail


class FamilyTests(unittest.TestCase):
    def test_exact_enumerated_urns(self):
        for n in (4, 6, 9):
            for k in range(n+1):
                for m in range(n+1):
                    counts = [sum(i < k for i in choice) for choice in combinations(range(n),m)]
                    for x in range(min(k,m)+1):
                        expected = sum(c>=x for c in counts)/comb(n,m)
                        self.assertAlmostEqual(hypergeom_tail(n,k,m,x),expected,places=12)

    def test_bh_in_original_order(self):
        expected = [.04, .03, .04, .008]
        for observed, target in zip(bh([.04,.015,.03,.002]), [ .04,.03,.04,.008 ]):
            self.assertAlmostEqual(observed, target)
        self.assertEqual(bh([]), [])

    def test_missing_ids_and_empty_hit_sets(self):
        rows = analyze(set("abcde"), set("ab"), {"first":set("abz"),"other":set("cde")})
        self.assertEqual(rows[0]["unmatched"],1)
        self.assertAlmostEqual(rows[0]["pvalue"],.1)
        self.assertAlmostEqual(rows[0]["adjusted_p"],.2)
        self.assertEqual(rows[1]["hits"],0)
        self.assertEqual(rows[1]["pvalue"],1)
        with self.assertRaises(ValueError):
            analyze(set("ab"),set("ac"),{})
