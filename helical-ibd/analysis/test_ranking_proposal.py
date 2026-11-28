"""Checks for the review outputs. Run: python analysis/test_ranking_proposal.py (no atlas or credentials)."""
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

from combined_proposal import propose

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"


class RankingProposalTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lit = pd.read_csv(RES / "ranked_full_noatlas.csv")
        cls.data = pd.read_csv(RES / "data_only_rank.csv")
        cls.priors = pd.read_csv(RES / "priors.csv", usecols=["ensembl_id", "ot_animal_model"])
        cls.top = cls.lit[cls.lit["rank"].notna()].sort_values("rank")

    def test_release_and_proposal_are_in_sync(self):
        out = propose(self.lit, self.data, self.priors)
        pd.testing.assert_frame_equal(out.reset_index(drop=True), pd.read_csv(RES / "combined_proposal.csv"))
        release = pd.read_csv(ROOT / "submission" / "top100_noatlas.csv")
        self.assertEqual(release.gene.tolist(), self.top.hgnc_symbol.tolist())
        self.assertEqual(set(out.gene), set(release.gene))
        self.assertEqual(out.tier.tolist(), self.top.tier.tolist())
        fixed = out.tier != 2
        self.assertTrue((out.loc[fixed, "ed_rank"] == out.loc[fixed, "proposal_rank"]).all())
        self.assertTrue(out.atlas_bonus.between(0, .01).all())
        no_bonus = self.top[["lof_risk", "clinical_failure", "broad_mechanism"]].any(axis=1)
        self.assertTrue(out.loc[out.ensembl_id.isin(self.top.loc[no_bonus, "ensembl_id"]), "atlas_bonus"].eq(0).all())

    def test_null_and_missing_evidence_restore_literature_order(self):
        for data, cap in [(self.data, 0), (self.data.iloc[:0], .1)]:
            out = propose(self.lit, data, self.priors, cap)
            self.assertEqual(out.ensembl_id.tolist(), self.top.ensembl_id.tolist())

    def test_cap_sensitivity_does_not_overwrite_review_csv(self):
        with tempfile.TemporaryDirectory() as tmp:
            r = Path(tmp)
            for name in ("ranked_full_noatlas.csv", "data_only_rank.csv", "priors.csv"):
                (r / name).symlink_to(RES / name)
            reviewed = r / "combined_proposal.csv"
            reviewed.write_text("existing review")
            subprocess.run([sys.executable, str(ROOT / "analysis" / "combined_proposal.py"),
                            "--res", str(r), "--bonus-cap", "0.10"], check=True, capture_output=True)
            self.assertEqual(reviewed.read_text(), "existing review")
            self.assertEqual(len(pd.read_csv(r / "combined_proposal_cap_0.1.csv")), 100)

    def test_pilot_is_disjoint_testable_and_current(self):
        panel = pd.read_csv(RES / "ko_pilot.csv").set_index("ensembl_id", verify_integrity=True)
        self.assertEqual(len(panel), 60)
        self.assertEqual(panel.source.eq("pos_control").sum(), 5)
        neg = panel.source.eq("neg_control")
        self.assertEqual(neg.sum(), 20)
        self.assertFalse(panel.index[neg].isin(self.lit.ensembl_id).any())
        candidates = panel[~neg & panel.source.ne("pos_control")]
        ranks = self.top.set_index("ensembl_id")["rank"]
        self.assertTrue(candidates.ed_rank.eq(ranks.reindex(candidates.index)).all())
        for label, col in [("Fibroblasts", "bin_fibroblasts"), ("Macrophages CD163-hi", "bin_cd163hi")]:
            self.assertTrue(panel.loc[panel.ko_label.str.contains(label), col].gt(0).all())
        self.assertTrue(panel.knockout_testable.all())


if __name__ == "__main__":
    unittest.main()
