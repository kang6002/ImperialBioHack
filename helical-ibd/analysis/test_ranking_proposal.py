"""Checks for the review outputs. Run: python analysis/test_ranking_proposal.py (no atlas or credentials)."""
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

from combined_proposal import propose
from combined_submission import build, BYSTANDERS, FLAGS, ROLE

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"


class RankingProposalTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lit = pd.read_csv(RES / "ranked_full_noatlas.csv")
        cls.data = pd.read_csv(RES / "data_only_rank.csv")
        cls.priors = pd.read_csv(RES / "priors.csv", usecols=["ensembl_id", "ot_animal_model"])
        cls.top = cls.lit[cls.lit["rank"].notna()].sort_values("rank")

    def test_combined_release_rebuild_and_section_contract(self):
        out = build(RES)
        pd.testing.assert_frame_equal(out, pd.read_csv(RES / "combined_submission_evidence.csv"))
        pd.testing.assert_frame_equal(out[["rank", "gene"]], pd.read_csv(ROOT / "submission/top100_combined.csv"))
        self.assertEqual(out["rank"].tolist(), list(range(1, 101)))
        self.assertTrue(out.gene.is_unique and out.ensembl_id.is_unique)
        self.assertEqual(out.section.tolist(), sorted(out.section))
        a, b, c = (out[out.section.eq(s)] for s in "ABC")
        self.assertEqual(out.section.value_counts().sort_index().tolist(), [10, 74, 10, 6])
        self.assertTrue(a.stage.ge(3).all() and "IL23R" in set(a.gene))
        self.assertTrue((b.genetics_score.ge(.3) & (b.drug_score.ge(.8) | b.gene.isin(ROLE))).all())
        self.assertTrue(set("BACH2 GPR35 CCL20 SMAD3 CARD9 CYLD PLCG2 PTPN22".split()) <= set(b.gene))
        self.assertTrue(10 <= len(c) <= 15)
        self.assertTrue(set("PDE4B IL1B INHBA JAK3 CTSS IL18 ITGAV".split()) <= set(c[c.lit_rank.isna()].gene))
        self.assertTrue((c.log2FC.gt(0) & c.padj.lt(.05) & c.rho.ge(.3) & c.q.lt(.05) &
                         c.rho_cd.gt(0) & c.q_cd.lt(.05) & c.drug_score.ge(.8)).all())
        self.assertEqual(set(c[c.ot_overall.lt(.1) & c.genetics_score.fillna(0).eq(0)].gene), {"FCGR3A", "CASP1"})
        self.assertNotIn("CD52", set(out.gene))
        for lab, rows in c.groupby("label"):
            f = RES / "de" / f"de_{lab.replace(' ', '_').replace('-', '_')}_inflamed_vs_healthy.csv"
            de = pd.read_csv(f).set_index("ensembl_id").loc[rows.ensembl_id]
            self.assertTrue((de.replicated & de.log2FC_discovery.gt(0) & de.log2FC_replication.gt(0)).all())
        self.assertTrue(out.atlas_bonus.between(0, .05).all())
        self.assertGreater(out.atlas_bonus.max(), .01)
        self.assertTrue(all(scores.is_monotonic_decreasing for _, scores in out.groupby("section").score))
        flags = pd.read_csv(RES / "priors.csv", low_memory=False).set_index("ensembl_id").loc[out.ensembl_id, FLAGS]
        d = out[out.section.eq("D")]
        self.assertEqual(d.gene.tolist(), "ETV7 FTH1 CSF2RB SRGN CXCL10 SLAMF7".split())
        self.assertEqual(d["rank"].tolist(), list(range(95, 101)))
        oe = pd.read_csv(RES / "oe_screen_fibroblasts_scores.csv")
        oe = oe[~oe.model_invisible.astype(bool) & oe.ensembl_id.notna()].set_index("ensembl_id")
        self.assertTrue((oe.mean_shift.reindex(d.ensembl_id) > oe[oe.role.eq("neg_control")].mean_shift.max()).all())
        self.assertFalse(flags[~out.section.eq("D").values].any().any())
        self.assertFalse(flags.loc[d.ensembl_id, ["avoid", "lof_risk", "broad_mechanism", "implausible"]].any().any())
        self.assertFalse(set(out[out.section.ne("D")].gene) & (BYSTANDERS | {"CXCL10", "S1PR1"}))
        self.assertFalse(set(out.gene) & (BYSTANDERS | {"S1PR1"}))
        self.assertLessEqual(out.pathways.dropna().str.split(";").explode().value_counts().max(), 10)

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
