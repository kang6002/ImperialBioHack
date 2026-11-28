# %%
# --- Cell 1: environment check ---------------------------------------------
import sys
print("Python:", sys.version.split()[0])
assert sys.version_info[:2] == (3, 11), (
    "Wrong Python. massspecgym needs 3.11 - its dependencies have no 3.12 wheels. "
    "Rebuild with: conda create -n novogaia python=3.11 -y"
)
import rdkit
import massspecgym
print("rdkit:", rdkit.__version__)
print("environment OK")

# %%
# --- Cell 2: load the spectra ----------------------------------------------
# MassSpecGym: public benchmark of mass spectra with known structures.
from massspecgym.utils import load_massspecgym

df = load_massspecgym()
print("spectra:", f"{len(df):,}")
print("columns:", list(df.columns))

# %%
# --- Cell 3: what the columns mean -----------------------------------------
#   mzs, intensities ... the spectrum itself: peak positions and heights
#   smiles, inchikey  ... the molecule's identity (the answer key)
#   formula, parent_mass, precursor_mz, adduct ... what was ionised, and how
#   instrument_type, collision_energy ... how it was measured
#   fold              ... the official train/validation/test split
#
# Use inchikey, NOT smiles, to count molecules. The same compound appears under
# several SMILES when stereochemistry is written differently.
print("rows (spectra):   ", f"{len(df):,}")
print("unique SMILES:    ", f"{df.smiles.nunique():,}")
print("unique InChIKeys: ", f"{df.inchikey.nunique():,}   <- the real count")
print()
print(round(len(df) / df.inchikey.nunique(), 1), "spectra per molecule")
df.head(3)

# %%
# --- Cell 4: one molecule --------------------------------------------------
# RDKit turns a SMILES string into a molecule object. It renders as a drawing.
from rdkit import Chem

example = df.smiles.iloc[0]
mol = Chem.MolFromSmiles(example)
print("SMILES:", example)
print("atoms:", mol.GetNumAtoms())
mol

# %%
# --- Cell 5: drug-likeness -------------------------------------------------
# QED is a 0-1 drug-likeness score. The rest are the properties medicinal
# chemists actually look at.
from rdkit.Chem import Descriptors, Crippen, Lipinski, QED


def describe(smiles):
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return None
    return {
        "smiles": smiles,
        "mw": round(Descriptors.MolWt(m), 1),
        "logp": round(Crippen.MolLogP(m), 2),
        "hbd": Lipinski.NumHDonors(m),
        "hba": Lipinski.NumHAcceptors(m),
        "tpsa": round(Descriptors.TPSA(m), 1),
        "rotatable": Lipinski.NumRotatableBonds(m),
        "qed": round(QED.qed(m), 3),
    }


describe(example)

# %%
# --- Cell 6: across a sample -----------------------------------------------
import pandas as pd

mols = df.drop_duplicates("inchikey")[["inchikey", "smiles"]].head(2000)
props = pd.DataFrame([r for r in (describe(s) for s in mols.smiles) if r is not None])
print("described:", len(props))
props.describe().round(2)

# %%
# --- Cell 7: load NPAtlas --------------------------------------------------
# ~36,000 natural products WITH their producing organism.
npa = pd.read_csv("data/npatlas.tsv", sep="\t", low_memory=False)
print("NPAtlas compounds:", f"{len(npa):,}")
print()
print(npa.origin_type.value_counts())

# %%
# --- Cell 8: join the two databases ----------------------------------------
# Match on the first 14 characters of the InChIKey. That block encodes the
# molecular skeleton; the rest encodes stereochemistry, which the two databases
# annotate inconsistently. A strict full-key join silently loses real matches.
msg_mols = df[["inchikey", "smiles"]].drop_duplicates("inchikey").copy()
msg_mols["ik14"] = msg_mols.inchikey.str.split("-").str[0]
npa["ik14"] = npa.compound_inchikey.str.split("-").str[0]

matched = (
    msg_mols.merge(
        npa[["ik14", "compound_name", "origin_type", "genus",
             "origin_species", "mibig_ids"]],
        on="ik14", how="inner",
    )
    .drop_duplicates("ik14")
)
fungal = matched[matched.origin_type.str.contains("Fung", case=False, na=False)].copy()

print(f"MassSpecGym unique molecules: {len(msg_mols):,}")
print(f"  found in NPAtlas:           {len(matched):,}")
print(f"  of fungal origin:           {len(fungal):,}")
print()
print(fungal.genus.value_counts().head(10))

# %%
# --- Cell 9: which fungal compounds can actually be produced? --------------
# A known biosynthetic gene cluster (BGC) means the compound can be made in an
# engineered strain. Without one you can only extract it from the fungus.
#
# mibig_ids is a STRING that looks like a list; empty entries are the literal
# characters "[]". Use ast.literal_eval, never eval, on downloaded data.
import ast

fungal["bgc_list"] = fungal.mibig_ids.fillna("[]").apply(ast.literal_eval)
fungal["n_bgc"] = fungal.bgc_list.apply(len)
print(f"fungal compounds with a known BGC: {(fungal.n_bgc > 0).sum()} of {len(fungal)}")
print()
print(fungal.n_bgc.value_counts().sort_index())

# %%
# --- Cell 10: the benchmark / discovery split ------------------------------
# BENCHMARK: already in NPAtlas. Known natural products. If the method ranks the
#   real fungal drugs highly, the method works.
# DISCOVERY: not in NPAtlas. Where anything genuinely new would be.
benchmark = msg_mols[msg_mols.ik14.isin(matched.ik14)]
discovery = msg_mols[~msg_mols.ik14.isin(matched.ik14)]
print(f"benchmark (known natural products): {len(benchmark):,}")
print(f"discovery (uncatalogued):           {len(discovery):,}")

# %%
# --- Cell 11: structural novelty -------------------------------------------
# Tanimoto similarity: 1.0 = identical, 0.0 = nothing in common.
# The reference set is what makes this meaningful - use NPAtlas, an actual
# catalogue of what is already known.
from rdkit.Chem import rdFingerprintGenerator
from rdkit import DataStructs

gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def fingerprint(smiles):
    m = Chem.MolFromSmiles(smiles)
    return gen.GetFingerprint(m) if m is not None else None


ref_smiles = npa.compound_smiles.dropna().head(3000)
reference = [fp for fp in (fingerprint(s) for s in ref_smiles) if fp is not None]
print("reference set:", len(reference), "known natural products")


def novelty(smiles):
    """0 = identical to something known, 1 = unlike anything in the reference."""
    fp = fingerprint(smiles)
    if fp is None or not reference:
        return None
    return 1 - max(DataStructs.BulkTanimotoSimilarity(fp, reference))


sample = discovery.head(200).copy()
sample["novelty"] = sample.smiles.apply(novelty)
print()
print("most structurally distinct from known natural products:")
sample.nlargest(10, "novelty")[["smiles", "novelty"]]
