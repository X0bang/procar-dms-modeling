#!/usr/bin/env python3
"""
CHEMISTRY OR CODON? — the proper test.

An earlier attempt split barcodes by hashing the whole cDNA string, which just
splits barcodes at random and therefore tests reproducibility, not the codon
confound. This version reconstructs the ACTUAL codon at each mutated position and
asks whether the same amino acid, encoded by DIFFERENT codons, gives the same score.

Why it matters. Synonymous barcode effects in this library are reproducible across
biological replicates (r ~ 0.3, i.e. ~44% of the protein-level variance). Each amino
acid is represented by a particular set of synonymous codons, so an apparent
"residue chemistry" signal could really be an averaged codon-usage effect. That
distinction decides whether anything here can transfer to a new construct:
membrane chemistry transfers, codon usage does not.

Reconstruction. The 24-nt barcode covers c.1-12 and c.64-75 of the 75-nt TM, i.e.
codons 1-4 and 22-25. From the _wt barcode TGGCTGACTGTGTACTTGTTATGG:
    W1=TGG  L2=CTG  T3=ACT  V4=GTG        Y22=TAC  L23=TTG  L24=TTA  W25=TGG
Each variant's cDNA field then gives the substituted bases.
"""
import pathlib
import re
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy import stats

D = "/vast/projects/callab_procar_boyue/proCAR-DMS-modeling/raw-data/2026_04_Raw Data/"
HERE = pathlib.Path(__file__).resolve().parent

WT_CODON = {1: "TGG", 2: "CTG", 3: "ACT", 4: "GTG",
            22: "TAC", 23: "TTG", 24: "TTA", 25: "TGG"}
AA3to1 = dict(Ala="A", Arg="R", Asn="N", Asp="D", Cys="C", Gln="Q", Glu="E", Gly="G",
              His="H", Ile="I", Leu="L", Lys="K", Met="M", Phe="F", Pro="P", Ser="S",
              Thr="T", Trp="W", Tyr="Y", Val="V")
CODON_TABLE = {}
for b1 in "TCAG":
    for b2 in "TCAG":
        for b3 in "TCAG":
            CODON_TABLE[b1 + b2 + b3] = None
_std = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")
_order = [a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"]
CODON_TABLE = dict(zip(_order, _std))

bc = pd.read_csv(D + "surface_barcode_scores_normalised_filtered.csv")
bc["pv"] = bc.ID.str.split("|").str[0].str.strip()
bc["cdna"] = bc.ID.str.split("|").str[1].fillna("").str.strip()

sub_re = re.compile(r"([A-Z][a-z]{2,3})(\d+)([A-Z][a-z]{2,3})")
snv_re = re.compile(r"c\.(\d+)([ACGT])>([ACGT])")

rows = []
for r in bc.itertuples():
    subs = sub_re.findall(r.pv)
    if not subs or "ins" in r.pv or "del" in r.pv:
        continue
    muts = defaultdict(dict)
    for pos, ref, alt in snv_re.findall(r.cdna):
        p = int(pos)
        codon_i = (p - 1) // 3 + 1
        within = (p - 1) % 3
        muts[codon_i][within] = (ref, alt)
    for _, pos_s, alt3 in subs:
        pos = int(pos_s)
        if pos not in WT_CODON or alt3 not in AA3to1:
            continue
        cod = list(WT_CODON[pos])
        ok = True
        for i, (ref, alt) in muts.get(pos, {}).items():
            if cod[i] != ref:
                ok = False
                break
            cod[i] = alt
        cod = "".join(cod)
        if not ok or CODON_TABLE.get(cod) != AA3to1[alt3]:
            continue          # reconstruction failed its own check; drop
        rows.append(dict(pos=pos, aa=AA3to1[alt3], codon=cod, score=r.score_norm,
                         variant=r.pv))

d = pd.DataFrame(rows)
print("=" * 90)
print("CODON RECONSTRUCTION")
print("=" * 90)
print(f"  reconstructed and self-verified : {len(d)} (position, codon) observations")
print(f"  positions                       : {sorted(d.pos.unique())}")
print(f"  amino acids with >1 codon used  : "
      f"{(d.groupby(['pos','aa']).codon.nunique() > 1).sum()} of {d.groupby(['pos','aa']).ngroups}")

# --- the test: does codon explain variance BEYOND amino acid? ----------------
multi = d.groupby(["pos", "aa"]).filter(lambda g: g.codon.nunique() > 1 and len(g) >= 4)
print()
print("=" * 90)
print("TEST — within one (position, amino acid), do different codons differ?")
print("=" * 90)
print(f"  usable (position, amino acid) groups with >=2 codons and >=4 barcodes: "
      f"{multi.groupby(['pos','aa']).ngroups}")

if multi.groupby(["pos", "aa"]).ngroups >= 5:
    fs, ps = [], []
    for (p, a), g in multi.groupby(["pos", "aa"]):
        grps = [x.score.values for _, x in g.groupby("codon") if len(x) >= 2]
        if len(grps) >= 2:
            f = stats.f_oneway(*grps)
            fs.append(f.statistic)
            ps.append(f.pvalue)
    ps = np.array(ps)
    print(f"  one-way ANOVA of score on codon, within each (position, aa):")
    print(f"    n groups tested        : {len(ps)}")
    print(f"    p < 0.05               : {(ps < 0.05).sum()}  (expected by chance {0.05*len(ps):.1f})")
    print(f"    median p               : {np.median(ps):.3f}")
    # variance partition
    tot = multi.score.var(ddof=1)
    within_aa = multi.groupby(["pos", "aa"]).score.transform("mean")
    v_aa = within_aa.var(ddof=1)
    within_codon = multi.groupby(["pos", "aa", "codon"]).score.transform("mean")
    v_codon = within_codon.var(ddof=1) - v_aa
    print()
    print(f"  variance of score explained by amino acid identity : {v_aa/tot:6.1%}")
    print(f"  additional variance explained by codon within aa   : {max(v_codon,0)/tot:6.1%}")
    print(f"  residual (barcode/measurement)                     : "
          f"{max(tot - v_aa - max(v_codon,0),0)/tot:6.1%}")

print()
print("=" * 90)
print("INTERPRETATION")
print("=" * 90)
print("""  If codon-within-amino-acid explains little beyond amino acid identity, the
  residue-level signal is genuine chemistry and can in principle transfer to a new
  construct. If it explains a comparable share, the 'chemistry' is partly codon
  usage and will NOT transfer - which would be a serious limit on any virtual DMS.""")

d.to_csv(HERE / "codon_reconstructed.csv", index=False)
print(f"\nwrote {HERE/'codon_reconstructed.csv'}")
