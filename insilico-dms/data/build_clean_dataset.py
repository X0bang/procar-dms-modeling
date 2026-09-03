#!/usr/bin/env python3
"""
Build the single clean variant table that all downstream analysis should use.

WHY THIS EXISTS. The delivered R pipeline mis-classifies a set of nonsense variants,
and the error propagates into the tables that describe the amino-acid landscape:

  01__surface_qc_and_scoring.R, classify_variants():
      str_detect(ID, "p\\\\.(Trp1|Leu2|Thr3)([^0-9]|$).*Stop")
  The `([^0-9]|$)` after the position number requires a character between the
  position and "Stop", so a plain `p.Leu2Stop` never matches. 28 genuinely dead
  early-stop barcodes are therefore labelled "Other" and enter the modelling set,
  and 22 of them are tabulated in surface_core_collapsed_scores.csv as if they were
  amino-acid SUBSTITUTIONS at core position c-1 (e.g. `p.Leu2Stop, p.Thr3Glu` is
  recorded as "residue E at c-1, score -0.257").

  Measured impact: the c-1 level moves 1.062 -> 1.103 once they are removed, which
  flattens what had been described as a monotone N-side gradient.

The inherited R scripts are left untouched (they overwrite their own inputs and
there is no version control); this module re-derives the classification correctly
from the barcode-level scores instead.

Outputs
  clean_variants.csv   one row per protein variant: score, n_barcodes, class, block, slots
  clean_barcodes.csv   barcode level, same annotations, for random-effect models
"""
import pathlib
import re

import numpy as np
import pandas as pd

D = "/vast/projects/callab_procar_boyue/proCAR-DMS-modeling/raw-data/2026_04_Raw Data/"
OUT = pathlib.Path(__file__).resolve().parent

AA3to1 = dict(Ala="A", Arg="R", Asn="N", Asp="D", Cys="C", Gln="Q", Glu="E", Gly="G",
              His="H", Ile="I", Leu="L", Lys="K", Met="M", Phe="F", Pro="P", Ser="S",
              Thr="T", Trp="W", Tyr="Y", Val="V")
AA = r"[A-Z][a-z]{2,3}"          # {2,3} because "Stop" is four characters

bc = pd.read_csv(D + "surface_barcode_scores_normalised_filtered.csv")
bc["variant"] = bc.ID.str.split("|").str[0].str.strip()
bc["cdna"] = bc.ID.str.split("|").str[1].fillna("").str.strip()


def classify(pv):
    """Correct replacement for the R classify_variants()."""
    if pv.startswith("_sy"):
        return "SY"
    if pv == "_wt":
        return "WT"
    stops = [int(p) for _, p, a in re.findall(rf"({AA})(\d+)({AA})", pv) if a == "Stop"]
    if stops:
        # a stop before the hydrophobic core truncates the TM entirely
        return "Early STOP" if min(stops) <= 3 else "Late STOP"
    return "Other"


def block_slots(pv):
    """(block, slotA, slotB) for the four clean two-slot 20x20 designs."""
    for pref, blk in (("p.Trp1_Leu2ins", "N-ins"), ("p.Leu24_Trp25ins", "C-ins")):
        m = re.fullmatch(rf"{re.escape(pref)}((?:{AA})+)", pv)
        if m:
            r = re.findall(AA, m.group(1))
            if len(r) == 2 and all(x in AA3to1 for x in r):
                return blk, AA3to1[r[0]], AA3to1[r[1]]
            return "other-ins", None, None
    d = {int(p): a for _, p, a in re.findall(rf"({AA})(\d+)({AA})", pv)}
    if not d:
        return "other", None, None
    if not all(a in AA3to1 for a in d.values()):
        return "nonsense", None, None
    if set(d) == {2, 3}:
        return "N-sub", AA3to1[d[2]], AA3to1[d[3]]
    if set(d) == {23, 24}:
        return "C-sub", AA3to1[d[23]], AA3to1[d[24]]
    if set(d) <= {1, 2, 3}:
        return "N-single", None, None
    if set(d) <= {23, 24, 25}:
        return "C-single", None, None
    return "other", None, None


bc["vclass"] = bc.variant.map(classify)
bs = bc.variant.map(block_slots)
bc["block"] = [x[0] for x in bs]
bc["slotA"] = [x[1] for x in bs]
bc["slotB"] = [x[2] for x in bs]
bc["terminus"] = np.where(bc.block.str.startswith("N"), "N",
                          np.where(bc.block.str.startswith("C"), "C", None))

# ---- what the R bug cost -------------------------------------------------
r_pat = re.compile(r"p\.(Trp1|Leu2|Thr3)([^0-9]|$).*Stop")
missed = bc[(bc.vclass == "Early STOP") & (~bc.ID.map(lambda s: bool(r_pat.search(s))))]
print("=" * 88)
print("CORRECTION TO THE DELIVERED PIPELINE")
print("=" * 88)
print(f"  early-stop barcodes the R regex misses : {len(missed)}")
print(f"  their mean score                       : {missed.score_norm.mean():+.3f}"
      f"   (an early stop should be ~0)")
print(f"  they were labelled                     : "
      f"{missed.variant_class.value_counts().to_dict()}")

print()
print("=" * 88)
print("CLEAN DATASET")
print("=" * 88)
print(bc.groupby("vclass").agg(barcodes=("score_norm", "size"),
                               variants=("variant", "nunique"),
                               mean=("score_norm", "mean")).round(3).to_string())
print()
print(bc[bc.vclass == "Other"].groupby("block").agg(
    barcodes=("score_norm", "size"), variants=("variant", "nunique"),
    mean=("score_norm", "mean")).round(3).to_string())

var = (bc.groupby(["variant", "vclass", "block", "terminus", "slotA", "slotB"], dropna=False)
       .agg(score=("score_norm", "mean"), sd=("score_norm", "std"),
            n_barcodes=("score_norm", "size")).reset_index())

bc.to_csv(OUT / "clean_barcodes.csv", index=False)
var.to_csv(OUT / "clean_variants.csv", index=False)
print(f"\nwrote {OUT/'clean_variants.csv'} ({len(var)} variants)")
print(f"wrote {OUT/'clean_barcodes.csv'} ({len(bc)} barcodes)")
