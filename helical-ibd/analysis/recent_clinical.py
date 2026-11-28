"""Recent IBD clinical programmes that Open Targets can't link to a target gene, then prior_clinical.csv = OT ∪ recent.

Why: OT `drugAndClinicalCandidates` (b1_ot_clinical.py) lists these drugs but with no mechanism/target, and Amass
DrugCore has the same gap (e.g. tulisokibart has no target link). So drug -> target is hand-mapped here, each row
with its evidence and a confidence. Only `high` and `medium` rows count towards prior_clinical.csv.

Evidence sources (all free except the 3-call Amass pilot, logged in team/STATUS.md):
  OT      = b1_drugs_without_target.csv (OT stage for CD/UC/IBD)
  CTGOV   = ClinicalTrials.gov API trial text/titles (Ed's b1_recent_ctgov.csv + Kang's verification)
  AMASS   = Amass TrialCore target-name pilot ("TL1A", "IL-36 receptor", "OSMR"), Sat 28 Nov ~19:00
  INN     = INN stem / published mechanism (e.g. -dustat = HIF-PH inhibitor, -tegrast = integrin antagonist)
Stage: 4 approved, 3, 2.5 (phase 2/3), 2. cd_stage = stage reached in Crohn's specifically (0 if UC-only).

Outputs: results/recent_clinical.csv (one row per drug x target)
         results/prior_clinical.csv  (one row per gene; same columns as prior_clinical_ot.csv, plus `sources`)
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "helical-ibd" / "results"
HGNC = ROOT / "data" / "external" / "hgnc_complete_set.txt"

# drug, targets, action, stage, cd_stage, confidence, evidence
RECENT = [
    ("TULISOKIBART", "TNFSF15", "inhibitor", 3, 3, "high", "anti-TL1A mAb; CTGOV IBD ph3 (Ed); AMASS pilot TL1A"),
    ("DUVAKITUG", "TNFSF15", "inhibitor", 3, 3, "high", "anti-TL1A mAb (TEV-48574); CTGOV ph3; AMASS pilot TL1A"),
    ("AFIMKIBART", "TNFSF15", "inhibitor", 3, 3, "high", "anti-TL1A mAb (RVT-3101/PF-06480605/RO7790121); CTGOV ph3; AMASS pilot"),
    ("SPY002", "TNFSF15", "inhibitor", 2, 0, "medium", "long-acting anti-TL1A (Spyre); CTGOV UC platform ph2"),
    ("ICOTROKINRA", "IL23R", "inhibitor", 3, 2.5, "high", "oral IL-23R antagonist peptide (JNJ-77242113); OT CD ph2/3; CTGOV ph3"),
    ("IVARMACITINIB", "JAK1", "inhibitor", 3, 2, "high", "selective JAK1 inhibitor (SHR0302); CTGOV ph3; OT CD ph2"),
    ("ZASOCITINIB", "TYK2", "inhibitor", 2, 2, "high", "allosteric TYK2 inhibitor (TAK-279); OT/CTGOV ph2"),
    ("TILPISERTIB FOSMECARBIL", "MAP3K8", "inhibitor", 2, 0, "medium", "TPL2 inhibitor (GS-4875/GS-5290); CTGOV UC ph2"),
    ("BALINATUNFIB", "TNF", "inhibitor", 2, 2, "medium", "oral TNF signalling inhibitor (SAR441566); OT/CTGOV CD ph2"),
    ("VERCIRNON", "CCR9", "inhibitor", 3, 3, "high", "CCR9 antagonist (CCX282); ph3 SHIELD failed in CD -> Ed's clinical_failure"),
    ("AZD7798", "CCR9", "inhibitor", 2, 0, "medium", "anti-CCR9 depleting mAb; CTGOV IBD ph2 (mucosal repair)"),
    ("GSK-2330811", "OSM", "inhibitor", 2, 2, "high", "CTGOV text: 'mAb that binds and inhibits Oncostatin M'; OT CD ph2"),
    ("SPESOLIMAB", "IL36R", "inhibitor", 2.5, 0, "high", "anti-IL-36R mAb; AMASS pilot: UC ph2 and ph2/3 (EUCTR2017-004230-28)"),
    ("LUSVERTIKIMAB", "IL7R", "inhibitor", 2, 0, "high", "anti-IL-7R mAb (OSE-127); OT UC ph2"),
    ("ECLITASERTIB", "RIPK1", "inhibitor", 2, 0, "medium", "RIPK1 inhibitor (SAR443122); OT UC ph2"),
    ("USNOFLAST", "NLRP3", "inhibitor", 2, 0, "medium", "NLRP3 inhibitor (ZYIL1); OT UC ph2"),
    ("TESNATILIMAB", "KLRK1", "inhibitor", 2, 2, "medium", "anti-NKG2D mAb (JNJ-64304500); OT CD ph2"),
    ("GLPG-3970", "SIK2;SIK3", "inhibitor", 2, 0, "medium", "SIK2/3 inhibitor; OT/CTGOV UC ph2"),
    ("IZILENDUSTAT", "EGLN1;EGLN2;EGLN3", "inhibitor", 2, 0, "medium", "HIF-PH inhibitor (GB004; INN -dustat); CTGOV UC ph2"),
    ("GARUTADUSTAT", "EGLN1;EGLN2;EGLN3", "inhibitor", 2, 0, "medium", "gut-restricted HIF-PH inhibitor (ISM5411; INN -dustat); CTGOV UC ph2a"),
    ("ONTUNISERTIB", "TGFBR1", "inhibitor", 2, 2, "medium", "gut-restricted ALK5 inhibitor (AGMB-129); CTGOV ph2b fibrostenotic CD; fibrosis-only, NOT Tier 1 (team decision 19:05; TGFBR1 stays lof_risk)"),
    ("ZOTEMTEGRAST", "ITGA4;ITGB7", "inhibitor", 2, 2, "medium", "oral a4b7 antagonist (MORF-057; INN -tegrast); CTGOV UC + CD ph2"),
    ("TAMUZIMOD", "S1PR1", "inhibitor", 2, 0, "medium", "S1P1 modulator = functional antagonist (VTX002); CTGOV UC ph2"),
    # Amass recency check (Ed-approved, 26 genes, 135 credits) + free CT.gov verification, Sat ~20:20
    ("ROCATINLIMAB", "TNFRSF4", "inhibitor", 2, 0, "high", "anti-OX40 mAb (KHK4083); AMASS recency hit + CTGOV NCT02647866 UC ph2 completed"),
    ("RAVAGALIMAB", "CD40", "inhibitor", 2, 0, "high", "anti-CD40 mAb (ABBV-323); CTGOV NCT03695185 UC ph2 completed (Amass query missed it)"),
    # agonists: evidence for agonism, NOT for inhibition (agonist_only stays True unless an inhibitor also exists)
    ("EFMARODOCOKIN ALFA", "IL22RA1", "agonist", 2, 2, "high", "IL-22Fc (UTTR1147A); CTGOV IBD ph2"),
    ("OMILANCOR", "LANCL2", "agonist", 2, 2, "medium", "LANCL2 agonist (BT-11); OT CD ph2"),
    ("ROSNILIMAB", "PDCD1", "agonist", 2, 0, "high", "PD-1 agonist mAb (ANB030); CTGOV text 'agonist antibody', UC ph2"),
    ("EFAVALEUKIN ALFA", "IL2RA;IL2RB", "agonist", 2, 0, "high", "Treg-selective IL-2 mutein (AMG 592); CTGOV UC ph2"),
    ("REZPEGALDESLEUKIN", "IL2RA;IL2RB", "agonist", 2, 0, "medium", "Treg-selective IL-2 conjugate; OT UC ph2"),
    ("PL-8177", "MC1R", "agonist", 2, 0, "medium", "MC1R agonist; CTGOV text 'agonist', UC ph2"),
    ("COBITOLIMOD", "TLR9", "agonist", 3, 0, "high", "TLR9 agonist oligonucleotide; OT UC ph3"),
    # listed for transparency, NOT counted (low confidence / unknown target)
    ("ELTREKIBART", "CXCL8;CXCL1", "inhibitor", 2, 0, "low", "LY3041658, believed anti-ELR+ CXC chemokine; mechanism not verified"),
    ("TROSUNILIMAB", "", "unknown", 2, 2, "unknown", "ABBV-382; CTGOV CD/UC platform ph2; target not verified"),
    ("SENLIZUMAB", "", "unknown", 3, 0, "unknown", "no CTGOV trials found; target not verified"),
]


# IBD trial status checked on ClinicalTrials.gov (Sat ~23:50, incl. dev codes). Rules:
#   withdrawn (no patients enrolled) -> not counted at all
#   failed (stopped for lack of efficacy / futility) -> listed, but gives NO stage credit
#   unverified (no IBD trial found under name or codes) -> downgraded to low (not counted)
TRIAL_STATUS = {
    "GSK-2330811": ("withdrawn", "NCT04151225 withdrawn before enrolment (narrow therapeutic window)"),
    "IZILENDUSTAT": ("failed", "GB004 UC ph2 terminated: lack of treatment benefit"),
    "VERCIRNON": ("failed", "ph3 terminated for lack of efficacy (SHIELD)"),
    "ECLITASERTIB": ("unverified", "no IBD trial on CT.gov under eclitasertib / SAR443122 / DNL758"),
    "EFAVALEUKIN ALFA": ("failed", "UC ph2 terminated at a prespecified futility analysis"),
    "REZPEGALDESLEUKIN": ("failed", "NCT04677179 terminated (enrolment futility)"),
    "TAMUZIMOD": ("terminated", "VTX002 UC ph2 terminated (reason not efficacy-specific on CT.gov); S1PR1 is approved anyway"),
    "BALINATUNFIB": ("terminated", "CD ph2 terminated (business decision); TNF is approved anyway"),
    "LUSVERTIKIMAB": ("verified", "OSE-127 NCT04882007 UC ph2 completed"),
    "USNOFLAST": ("verified", "ZYIL1 NCT06398808 ph2 completed"),
    "TESNATILIMAB": ("verified", "JNJ-64304500 NCT02877134 CD ph2 completed"),
    "OMILANCOR": ("verified", "BT-11 NCT03861143 ph2 completed"),
}


def main():
    h = pd.read_csv(HGNC, sep="\t", dtype=str, usecols=["symbol", "ensembl_gene_id"]).dropna()
    sym2ens = dict(zip(h.symbol, h.ensembl_gene_id))
    rows = []
    for drug, targets, action, stage, cd, conf, ev in RECENT:
        tl = [t for t in targets.split(";") if t]
        for t in tl or [""]:
            rows.append({"drug": drug, "symbol": t or None, "ensembl_id": sym2ens.get(t), "action": action,
                         "stage": stage, "cd_stage": cd, "n_targets": len(tl), "confidence": conf, "evidence": ev})
    rec = pd.DataFrame(rows)
    missing = rec[rec.symbol.notna() & rec.ensembl_id.isna()]
    assert missing.empty, f"symbols without Ensembl ID: {missing.symbol.tolist()}"
    rec["trial_status"] = rec.drug.map(lambda d: TRIAL_STATUS.get(d, ("active_or_completed", ""))[0])
    rec["trial_note"] = rec.drug.map(lambda d: TRIAL_STATUS.get(d, ("", ""))[1])
    rec.loc[rec.trial_status.isin(["withdrawn", "unverified"]), "confidence"] = "low"
    rec.to_csv(RES / "recent_clinical.csv", index=False)

    # gene-level aggregation of the counted rows, in prior_clinical_ot.csv's schema.
    # Failed programmes stay listed (drug name suffixed "(failed)") but contribute no stage.
    use = rec[rec.confidence.isin(["high", "medium"]) & rec.ensembl_id.notna()].copy()
    failed = use.trial_status.eq("failed")
    use.loc[failed, ["stage", "cd_stage"]] = 0
    use.loc[failed, "drug"] = use.loc[failed, "drug"] + " (failed)"
    inh = use.action.eq("inhibitor")
    g = use.assign(inh_stage=use.stage.where(inh, 0), spec_inh_stage=use.stage.where(inh & (use.n_targets <= 3), 0))
    agg = g.groupby(["ensembl_id", "symbol"]).agg(
        max_stage=("stage", "max"), max_stage_inhibitory=("inh_stage", "max"),
        max_stage_specific_inhibitory=("spec_inh_stage", "max"), max_cd_stage=("cd_stage", "max"),
        n_drugs=("drug", "nunique"), n_specific_drugs=("drug", lambda s: s[g.loc[s.index, "n_targets"] <= 3].nunique()),
        agonist_only=("action", lambda s: (s == "agonist").all()), drugs=("drug", lambda s: ";".join(sorted(set(s)))),
    ).reset_index()

    ot = pd.read_csv(RES / "prior_clinical_ot.csv").assign(sources="OT")
    agg = agg.assign(sources="recent")
    both = pd.concat([ot, agg], ignore_index=True)
    num = ["max_stage", "max_stage_inhibitory", "max_stage_specific_inhibitory", "max_cd_stage", "n_drugs", "n_specific_drugs"]
    out = both.groupby("ensembl_id").agg(
        symbol=("symbol", "first"), **{c: (c, "max") for c in num[:4]},
        n_drugs=("n_drugs", "sum"), n_specific_drugs=("n_specific_drugs", "sum"),
        agonist_only=("agonist_only", "all"),
        drugs=("drugs", lambda s: ";".join(sorted({d for x in s.dropna() for d in str(x).split(";")}))),
        sources=("sources", lambda s: "+".join(sorted(set(s)))),
    ).reset_index().sort_values(["max_stage_specific_inhibitory", "max_stage"], ascending=False)
    out.to_csv(RES / "prior_clinical.csv", index=False)

    new = out[out.sources == "recent"]
    print(f"recent_clinical.csv: {len(rec)} drug x target rows ({len(use)} counted)")
    print(f"prior_clinical.csv: {len(out)} genes = {len(ot)} OT + {len(new)} new from recent; "
          f"{(out.sources == 'OT+recent').sum()} OT genes updated")
    print("new genes:", ", ".join(f"{r.symbol}({r.max_stage}{', agonist' if r.agonist_only else ''})" for r in new.itertuples()))


if __name__ == "__main__":
    main()
