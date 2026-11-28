# -*- coding: utf-8 -*-
"""Self-contained unit tests (no external data / chips needed)."""
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import pyhaplogrep as ph  # noqa: E402


class TestPosOf(unittest.TestCase):
    def test_pos(self):
        self.assertEqual(ph.pos_of("15261A"), 15261)
        self.assertEqual(ph.pos_of("114A"), 114)
        self.assertEqual(ph.pos_of("garbage"), -1)


class TestObsFromGt(unittest.TestCase):
    def setUp(self):
        # tiny fake ref: pos1=A pos2=C pos3=G pos4=T
        self.ref = "ACGT"

    def test_homozygous_nonref(self):
        raw = [(1, "GG"), (2, "CC"), (3, "TT")]
        obs = ph.obs_from_gt(raw, self.ref)
        # pos1 ref A, GG -> 1G ; pos2 ref C, CC == ref -> none ; pos3 ref G, TT -> 3T
        self.assertEqual(obs, {"1G", "3T"})

    def test_heterozygous_picks_nonref(self):
        raw = [(2, "CT")]  # ref C -> non-ref allele T
        obs = ph.obs_from_gt(raw, self.ref)
        self.assertEqual(obs, {"2T"})

    def test_skips_bad_gt(self):
        raw = [(1, "D"), (2, "--")]
        self.assertEqual(ph.obs_from_gt(raw, self.ref), set())


class TestClassify(unittest.TestCase):
    def setUp(self):
        self.nodes = {
            "R":  dict(polys=[], depth=0, path=set()),
            "H":  dict(polys=["2706G", "7028C"], depth=1,
                       path={"2706G", "7028C"}),
            "H1": dict(polys=["3010A"], depth=2,
                       path={"2706G", "7028C", "3010A"}),
        }
        self.weights = {}  # all default 1.0

    def test_basic_h(self):
        best, tops, priv = ph.classify(self.nodes, self.weights,
                                       {"2706G", "7028C"})
        self.assertEqual(best[3], "H")
        self.assertEqual(priv, [])

    def test_does_not_overreach(self):
        # 3010A not observed -> must stop at H, not H1
        best, _, _ = ph.classify(self.nodes, self.weights, {"2706G", "7028C"})
        self.assertEqual(best[3], "H")

    def test_pushes_down_when_observed(self):
        best, _, _ = ph.classify(self.nodes, self.weights,
                                 {"2706G", "7028C", "3010A"})
        self.assertEqual(best[3], "H1")

    def test_tie_prefers_shallower(self):
        # equal evidence for H and H1 -> H (depth asc)
        best, tops, _ = ph.classify(self.nodes, self.weights,
                                    {"2706G", "7028C"})
        names = [t[3] for t in tops]
        self.assertEqual(names[0], "H")

    def test_private_reported(self):
        best, _, priv = ph.classify(self.nodes, self.weights,
                                    {"2706G", "7028C", "1234A"})
        self.assertIn("1234A", priv)

    def test_deterministic(self):
        obs = {"2706G", "7028C", "3010A", "1234A"}
        runs = {ph.classify(self.nodes, self.weights, obs)[0][3] for _ in range(50)}
        self.assertEqual(len(runs), 1)


class TestFasta(unittest.TestCase):
    def test_wrapped_seq(self):
        import tempfile
        with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as f:
            f.write(">x\nACGT\nACGT\n")
            p = f.name
        try:
            self.assertEqual(ph.load_fasta_seq(p), "ACGTACGT")
        finally:
            os.unlink(p)


if __name__ == "__main__":
    unittest.main()
