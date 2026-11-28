"""Step 4 curated lists (owner: Ed).

Outputs helical-ibd/results/curated_lists.csv, one row per (gene, list), keyed on ensembl_id:
  list = clinical_failure -> SOFT: drug against it failed in IBD; keep out of Tier 1
         avoid           -> hard filter: inhibition is proven harmful/failed, or loss causes IBD (IL10 axis)
         lof_risk        -> SOFT: risk comes from loss of function (NOD2, ATG16L1...). Inhibiting them would mimic
                            disease, but they are top genetic IBD genes and likely on the hidden list. rank.py decides
                            (e.g. keep out of Tier 1, or test both ways across the two submissions).
         agonist_idea    -> protective; mention in the rationale, don't rank as an inhibition target
         broad_mechanism -> clinical evidence comes from non-specific drugs (steroids, 5-ASA, thiopurines,
                            methotrexate, NSAID-class annotations); keep but don't let it drive Tier 1
         pathway:<bucket> -> functional-coverage bucket for the Step 5 pathway cap and coverage check
Edit the dictionaries below; rerun is instant. Symbols are current HGNC and are mapped via the HGNC set.
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "helical-ibd" / "results"
HGNC = ROOT / "data" / "external" / "hgnc_complete_set.txt"

AVOID = {
    "IL10": "Loss of function causes very-early-onset IBD; anti-inflammatory",
    "IL10RA": "Loss of function causes very-early-onset IBD",
    "IL10RB": "Loss of function causes very-early-onset IBD",
    "IL17A": "Secukinumab worsened Crohn's disease (Hueber 2012)",
    "IL17RA": "Brodalumab worsened Crohn's disease; trial stopped early",
    "IL17F": "IL-17 axis blockade worsens Crohn's (same rationale as IL17A)",
    "TGFB1": "Loss of TGF-beta signalling drives colitis; blocking it conflicts with IBD biology (Ed decision, 00:50)",
    "NOD2": ("Direction of effect: major Crohn's NOD2 variants are loss of function, and NOD2 deficiency is linked to abnormal "
             "macrophage and fibroblast activation, so genetic association does not support inhibition (Ed decision, 02:00)"),
    "PDCD1": "Checkpoint blockade causes immune-mediated colitis; agonism (rosnilimab) is the IBD idea",
    "CD274": "PD-L1 blockade causes immune-mediated colitis",
    "S100A8": "Biomarker (faecal calprotectin), not a drug target",
    "S100A9": "Biomarker (faecal calprotectin), not a drug target",
}

LOF_RISK = {
    "ATG16L1": "Risk variant T300A impairs autophagy; inhibition would mimic disease",
    "IRGM": "Risk is reduced autophagy; inhibition would mimic disease",
    "PTPN2": "Loss of function increases IBD risk",
    "XIAP": "Loss of function causes monogenic IBD (XLP2)",
    "CYBB": "NADPH oxidase loss (CGD) causes IBD-like colitis",
    "NCF1": "NADPH oxidase loss causes CGD-associated colitis",
    "NCF2": "NADPH oxidase loss causes CGD-associated colitis",
    "NCF4": "NADPH oxidase loss causes CGD-associated colitis",
    "FOXP3": "Treg master regulator; loss causes IPEX enteropathy",
    "CTLA4": "Loss of function causes immune-dysregulation enteropathy",
    "LRBA": "Loss of function causes immune-dysregulation enteropathy",
    "TGFBR1": "Loss of TGF-beta signalling drives colitis",
    "TGFBR2": "Loss of TGF-beta signalling drives colitis; monogenic IBD gene",
}

# Soft: target was tested in IBD and the drug failed for efficacy. Keep out of Tier 1; don't hard-remove
# (the hidden list may still count them as "clinical evidence").
CLINICAL_FAILURE = {
    "CXCL10": "Eldelumab (anti-IP-10) missed the primary remission endpoint in the phase 2b UC trial (PMID 26721935)",
    "IFNG": "Fontolizumab failed to meet endpoints in Crohn's (no worsening, so soft; Kang review pt 4)",
    "SMAD7": "Mongersen (SMAD7 antisense) phase 3 in Crohn's stopped for futility",
    "CD80": "Abatacept failed in Crohn's and UC (phase 3)", "CD86": "Abatacept failed in Crohn's and UC (phase 3)",
    "ICAM1": "Alicaforsen failed in Crohn's (phase 3)",
    "MMP9": "Andecaliximab failed in UC; no Crohn's efficacy",
    "CCR9": "Vercirnon (CCR9 antagonist) phase 3 SHIELD failed in Crohn's (Ed decision, 00:50)",
    "IL13": "Tralokinumab and anrukinzumab failed in UC; QAX-576 failed in Crohn's",
    "MS4A1": "Rituximab failed in UC",
    "IL2RA": "Daclizumab and basiliximab (anti-CD25) failed in UC; current IBD approach is IL-2 agonism",
    "CD3E": "Visilizumab failed in UC with safety issues",
}

# Ed's decision (Sat ~20:35): genetics + an approved drug for an unrelated disease, implausible as IBD drugs.
# Demoted out of the list unless our own data supports them (data_support >= 0.5).
IMPLAUSIBLE = {g: "Heart channel / cancer enzyme / neuronal gene; IBD signal is genetic only (Ed decision, submission 1)"
               for g in ["DNMT3A", "KCNH8", "CACNA1C", "MYL2", "ESR1", "NRXN1", "GABRA2",
                         # same rule, applied by precedent (Kang 20:55): genetics-led, no plausible IBD drug
                         "GRIA4", "CDYL2", "SHC1", "TMEM163", "CPEB4",
                         # same rule (focus weighting, 23:30): neuronal/structural GWAS genes expressed in fibroblasts
                         "CACNA2D3", "SCN7A", "CSMD1", "NEGR1", "SEMA6D", "ADGRL2",
                         "GRIN2A", "CHRM3", "ERBB2", "ABL1", "FGFR1", "EZH2", "PDK1"]}

# Ed's decision: Tier-1 status rests on a drug whose real target is another gene -> rank in Tier 2.
NOT_TIER1 = {"ITGB1": "Natalizumab's real target is alpha4 (ITGA4)", "ELANE": "Sivelestat is a sepsis/ARDS drug; IBD trial unverified",
             "IL1RAP": "Spesolimab binds IL36R; IL1RAP is a ChEMBL complex-mapping artefact (precedent: ITGB1)"}

AGONIST = {
    "CSF2RA": "Sargramostim (GM-CSF agonist) trialled in Crohn's; missed primary endpoint",
    "CSF2RB": "Sargramostim (GM-CSF agonist) trialled in Crohn's; missed primary endpoint",
    "TLR9": "Cobitolimod is a TLR9 agonist (UC)",
    "IL22": "Epithelial repair; IL-22 agonists trialled in IBD",
    "IL10": "Anti-inflammatory; agonism tried (recombinant IL-10)",
    "IL2": "Low-dose IL-2 expands Tregs; trialled in IBD",
}

BROAD = {
    "NR3C1": "Corticosteroids", "PTGS1": "NSAID-class / 5-ASA annotation", "PTGS2": "NSAID-class / 5-ASA annotation",
    "ALOX5": "5-ASA annotation", "PPARG": "5-ASA annotation", "DHFR": "Methotrexate", "TYMS": "Methotrexate",
    "IMPDH1": "Thiopurines / mycophenolate", "IMPDH2": "Thiopurines / mycophenolate", "HPRT1": "Thiopurines",
    "PPIA": "Ciclosporin", "PPP3CA": "Ciclosporin / tacrolimus", "FKBP1A": "Tacrolimus",
    "MTOR": "Sirolimus / everolimus", "TUBB": "Thalidomide-class annotation",
    "PPAT": "Azathioprine / thiopurine annotation", "CRBN": "Thalidomide (cereblon)", "DDB1": "Thalidomide (cereblon complex)",
    "CUL4A": "Thalidomide (cereblon complex)", "RBX1": "Thalidomide (cereblon complex)", "MC2R": "ACTH (corticotropin)",
    "VDR": "Vitamin D supplementation", "FDPS": "Bisphosphonates (bone comorbidity)",
    "OPRM1": "Opioid antagonists (naltrexone): symptom/off-indication trials", "HRH1": "Antihistamines (off-indication)",
    "EPCAM": "Adecatumumab (oncology); epithelial marker",
    "SLC5A2": "SGLT2 inhibitors (diabetes comorbidity trials)", "SLC6A3": "Bupropion/modafinil (fatigue/depression trials)",
    "SLC6A2": "Bupropion/duloxetine (comorbidity)", "SLC6A4": "SSRIs (comorbidity)", "CNR1": "Cannabinoids (symptom trials)",
    "ATP4A": "Proton-pump inhibitors", "ATP4B": "Proton-pump inhibitors", "NTSR1": "Comorbidity/symptom drug annotation",
    "XDH": "Allopurinol (thiopurine co-therapy / gout)", "HMGCR": "Statins (comorbidity)", "NCBP1": "Non-specific drug annotation", "NCBP2": "Non-specific drug annotation",
}

PATHWAYS = {
    "TNF_NFkB": ["TNF", "TNFRSF1A", "TNFRSF1B", "LTA", "NFKB1", "RELA", "IKBKB", "MAP3K8", "RIPK1", "RIPK2", "TRAF6", "ADAM17", "TNFAIP3"],
    "IL23_Th17": ["IL23A", "IL12B", "IL23R", "IL12RB1", "IL12RB2", "IL12A", "RORC", "IL21", "IL6ST", "CCR6"],
    "JAK_STAT": ["JAK1", "JAK2", "JAK3", "TYK2", "STAT1", "STAT3", "STAT4", "SOCS1", "SOCS3"],
    "IL1_family": ["IL1B", "IL1A", "IL1R1", "IL1RAP", "IL18", "IL18R1", "IL33", "IL1RL1", "IL36G", "NLRP3", "CASP1"],
    "IL6_OSM_gp130": ["IL6", "IL6R", "OSM", "OSMR", "LIF", "IL11", "IL11RA"],
    "TL1A_DR3": ["TNFSF15", "TNFRSF25", "TNFRSF6B"],
    "trafficking": ["ITGA4", "ITGB7", "ITGB1", "ITGAL", "ITGB2", "MADCAM1", "VCAM1", "ICAM1", "CCR9", "CCL25",
                    "S1PR1", "S1PR5", "CCL2", "CCR2", "CCR1", "CXCL9", "CXCL10", "CXCR3", "CXCL8", "CXCR1", "CXCR2", "CCL20"],
    "microbe_sensing_autophagy": ["NOD2", "TLR4", "TLR2", "TLR5", "MYD88", "ATG16L1", "IRGM", "LRRK2", "CARD9", "NLRC4", "CYBB", "NCF4", "LACC1"],
    "fibrosis_stroma": ["IL11", "COL1A1", "COL3A1", "PDGFRA", "PDGFRB", "FAP", "TWIST1",
                        "MMP3", "MMP9", "MMP1", "TIMP1", "WNT5A", "CCN2", "LOX", "POSTN", "THBS1", "SERPINE1"],
    "Tcell_costim_checkpoint": ["CD28", "CD40", "CD40LG", "ICOS", "TNFRSF4", "TNFSF4", "TNFRSF9", "TNFRSF18", "CD3E", "IL2RA", "IL7R"],
    "interferon_myeloid_activation": ["IFNG", "IFNGR1", "IFNGR2", "IRF5", "IRF1", "TREM1", "TREM2", "CSF1R", "CSF2", "CSF2RB", "CSF3R", "FCGR3A", "TLR8"],
    "epithelial_barrier": ["HNF4A", "MUC2", "CDH1", "PTGER4", "FUT2", "INAVA", "GPR35", "SLC22A5", "ERAP2", "MUC1"],
}


def main():
    h = pd.read_csv(HGNC, sep="\t", dtype=str, usecols=["symbol", "ensembl_gene_id", "prev_symbol", "alias_symbol"])
    sym2ens = dict(zip(h["symbol"], h["ensembl_gene_id"]))
    for col in ("prev_symbol", "alias_symbol"):
        for s, e in zip(h[col], h["ensembl_gene_id"]):
            for x in (s.split("|") if isinstance(s, str) else []):
                sym2ens.setdefault(x, e)

    rows = [(g, "avoid", r) for g, r in AVOID.items()] + \
           [(g, "lof_risk", r) for g, r in LOF_RISK.items()] + \
           [(g, "implausible", r) for g, r in IMPLAUSIBLE.items()] + \
           [(g, "not_tier1", r) for g, r in NOT_TIER1.items()] + \
           [(g, "clinical_failure", r) for g, r in CLINICAL_FAILURE.items()] + \
           [(g, "agonist_idea", r) for g, r in AGONIST.items()] + \
           [(g, "broad_mechanism", r) for g, r in BROAD.items()] + \
           [(g, f"pathway:{p}", "") for p, gs in PATHWAYS.items() for g in gs]
    df = pd.DataFrame(rows, columns=["symbol", "list", "reason"])
    df.insert(0, "ensembl_id", df["symbol"].map(sym2ens))
    missing = df[df["ensembl_id"].isna()]["symbol"].unique()
    if len(missing):
        print("unmapped symbols:", list(missing))
    df = df.dropna(subset=["ensembl_id"]).drop_duplicates(["ensembl_id", "list"])
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / "curated_lists.csv", index=False)
    print(df["list"].str.split(":").str[0].value_counts().to_string())


if __name__ == "__main__":
    main()
