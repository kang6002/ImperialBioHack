"""Helper (Ed): condense exp_direction_evidence.jsonl to the sentences about knocking out the query gene + direction words, top 3 papers by
citations per gene. Usage: python exp_direction_digest.py results/exp_direction_evidence.jsonl > digest.txt. A reading aid only: the
classification itself must come from reading the abstracts (Il10-/- background trap, cell-type-specific knockouts).
"""
import json
import re
import sys

ALIAS = {"IL33R": ["IL1RL1", "ST2"], "PTPRC": ["CD45"], "TNFSF4": ["OX40L", "OX40 ligand"], "ALOX5AP": ["FLAP"],
         "CD40LG": ["CD40L", "CD154"], "PTGIR": ["IP receptor", "prostacyclin receptor", "Ptgir"], "IL6R": ["IL-6R", "IL-6 receptor"],
         "IL1R1": ["IL-1R1", "IL-1RI", "IL-1 receptor"], "ITGAL": ["LFA-1", "CD11a"], "TRAF3IP2": ["Act1"], "RORC": ["RORγt", "RORgammat", "RORγ"],
         "AHR": ["aryl hydrocarbon receptor"], "NFKBIA": ["IκBα", "IkappaBalpha", "IkBa"], "MAPK14": ["p38α", "p38alpha", "p38"],
         "GPR183": ["EBI2"], "SH2B3": ["LNK", "Lnk"], "CCR1": ["CCR1"], "RIPK2": ["RIP2", "Rip2", "RICK"], "TLR4": ["TLR4"],
         "PDE4A": ["PDE4"], "ERAP1": ["ERAAP"], "CD200": ["CD200"], "FAP": ["fibroblast activation protein"], "RSPO3": ["R-spondin 3", "Rspo3"],
         "PRKCQ": ["PKCθ", "PKC-theta", "PKCtheta"], "CYLD": ["CYLD"], "STAT3": ["STAT3"], "SYK": ["Syk"], "HDAC7": ["HDAC7"],
         "MUC1": ["Muc1"], "SLC9A3": ["NHE3"], "PPP5C": ["PP5"], "CD6": ["CD6"], "CD28": ["CD28"], "EGFR": ["EGFR", "EGF receptor"],
         "NOD2": ["Nod2"], "ADAM17": ["TACE"], "BACH2": ["Bach2"], "GPR35": ["GPR35"], "ERAP2": ["ERAP2"]}
KO = re.compile(r"(deficien|knock.?out|-/-|−/−|null|lacking|deletion|ablation|conditional|KO\b|blockade|antagonis|inhibit|neutraliz)", re.I)
DIR = re.compile(r"(protect|attenuat|ameliorat|resist|reduc|less severe|alleviat|exacerbat|aggravat|sever|worse|susceptib|spontaneous colitis|enhanc|increas)", re.I)


def sents(t):
    return re.split(r"(?<=[.!?])\s+", t or "")


for line in open(sys.argv[1]):
    g = json.loads(line)
    sym = g["symbol"]
    names = [sym] + ALIAS.get(sym, [])
    pat = re.compile("|".join(re.escape(n) for n in names), re.I)
    hits = []
    for p in g["papers"]:
        txt = (p.get("title") or "") + ". " + (p.get("abstract") or "")
        ss = [s for s in sents(txt) if pat.search(s) and (KO.search(s) or DIR.search(s)) and re.search(r"colitis|intestin|gut|IBD|Crohn|DSS|TNBS|inflamm", s, re.I)]
        if ss:
            hits.append((p.get("citationCount") or 0, p.get("pmid"), p.get("title"), ss))
    hits.sort(key=lambda h: -h[0])
    print(f"\n### {sym}  ({len(hits)}/{len(g['papers'])} papers relevant)")
    for c, pmid, title, ss in hits[:3]:
        print(f"  [{pmid}, {c} cit] {title[:110]}")
        for s in ss[:2]:
            print("     - " + s[:260])
