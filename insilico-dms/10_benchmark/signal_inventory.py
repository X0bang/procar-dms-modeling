#!/usr/bin/env python3
"""
SIGNAL INVENTORY — how much reproducible signal does this DMS actually contain,
and where does it live?

This is the decisive question for the whole project. Two independent audits found
that ~79% of the reproducible variance in the substitution heatmap is just the six
position means, and that a one-bit "N vs C" model already reaches rho=0.453. If the
residue-level signal is negligible everywhere, no descriptor model can be built and
the virtual-DMS goal fails on the data, not on the method.

Method: variance components at the barcode level, per design block.
  score_barcode = mu_variant + e_barcode ,  Var(e) = s2w
  reliability of a variant mean over n barcodes = s2b / (s2b + s2w/n)
  ceiling for predicting variant means = sqrt(mean reliability)      [deterministic predictor]
Signal is then partitioned into block mean / position / residue-level.

Nothing here uses any predictor. This is purely "what is there to predict".
"""
import re
import pathlib

import numpy as np
import pandas as pd

D = "/vast/projects/callab_procar_boyue/proCAR-DMS-modeling/raw-data/2026_04_Raw Data/"
HERE = pathlib.Path(__file__).resolve().parent

norm = pd.read_csv(D + "surface_barcode_scores_normalised_filtered.csv")
norm["variant"] = norm.ID.str.split("|").str[0].str.strip()

AA = r"[A-Z][a-z]{2,3}"          # {2,3}: "Stop" is four characters


def block_of(pv):
    if pv == "_wt" or pv.startswith("_sy"):
        return "control"
    if "del" in pv:
        return "deletion"
    if pv.startswith("p.Trp1_Leu2ins"):
        return "N-ins"
    if pv.startswith("p.Leu24_Trp25ins"):
        return "C-ins"
    pos = [int(p) for _, p, _ in re.findall(rf"({AA})(\d+)({AA})", pv)]
    if not pos:
        return "other"
    if set(pos) <= {1, 2, 3}:
        return "N-sub"
    if set(pos) <= {23, 24, 25}:
        return "C-sub"
    return "other"


norm["block"] = norm.variant.map(block_of)
norm["has_stop"] = norm.variant.str.contains("Stop")

print("=" * 92)
print("0.  LIBRARY COMPOSITION (filtered barcodes)")
print("=" * 92)
print(norm.groupby(["block", "has_stop"]).agg(
    barcodes=("score_norm", "size"), variants=("variant", "nunique"),
    mean=("score_norm", "mean"), sd=("score_norm", "std")).round(3).to_string())


def components(df):
    """Between/within variance components from barcode-level replicates."""
    g = df.groupby("variant").score_norm
    n = g.size()
    multi = n[n >= 2].index
    sub = df[df.variant.isin(multi)]
    if sub.variant.nunique() < 15:
        return None
    # pooled within-variant variance
    s2w = sub.groupby("variant").score_norm.var(ddof=1).mean()
    # between = var of variant means minus the sampling part
    means = df.groupby("variant").score_norm.mean()
    nbar = df.groupby("variant").score_norm.size()
    s2b = max(means.var(ddof=1) - (s2w / nbar).mean(), 1e-9)
    rel = (s2b / (s2b + s2w / nbar)).mean()
    return dict(n_variants=len(means), n_multi=len(multi), s2_within=s2w,
                s2_between=s2b, reliability=rel, ceiling=np.sqrt(rel))


print()
print("=" * 92)
print("1.  REPRODUCIBLE SIGNAL PER BLOCK   (stop-containing variants excluded)")
print("=" * 92)
print("    s2_between = real variant-to-variant variance;  ceiling = sqrt(reliability)")
print("    = the highest Spearman any deterministic predictor could reach in that block")
print()
ns = norm[~norm.has_stop]
rows = []
for b in ["N-ins", "C-ins", "N-sub", "C-sub"]:
    c = components(ns[ns.block == b])
    if c:
        rows.append(dict(block=b, **c))
inv = pd.DataFrame(rows)
print(inv.round(4).to_string(index=False))

print()
print("=" * 92)
print("2.  WHERE THE SIGNAL SITS: block mean vs residue-level, within each block")
print("=" * 92)
print("    After removing the block mean, how much RELIABLE variance is left to predict?")
print()
for b in ["N-ins", "C-ins", "N-sub", "C-sub"]:
    d = ns[ns.block == b]
    c = components(d)
    if not c:
        continue
    means = d.groupby("variant").score_norm.mean()
    print(f"  {b}:  block mean {means.mean():+.3f}   "
          f"true residue-level sd {np.sqrt(c['s2_between']):.3f}   "
          f"noise sd of a variant mean {np.sqrt(c['s2_within']/d.groupby('variant').size().mean()):.3f}")
    print(f"        -> reliability {c['reliability']:.3f},  ceiling {c['ceiling']:.3f},  "
          f"n_variants {c['n_variants']}")

print()
print("=" * 92)
print("3.  THE N/C OFFSET vs EVERYTHING ELSE")
print("=" * 92)
v = ns.groupby("variant").agg(score=("score_norm", "mean"), block=("block", "first"),
                              n=("score_norm", "size")).reset_index()
v = v[v.block.isin(["N-ins", "C-ins", "N-sub", "C-sub"])]
v["terminus"] = v.block.str[0]
tot = v.score.var(ddof=1)
resid_term = v.score.var(ddof=1) - v.groupby("terminus").score.transform("mean").var(ddof=1)
print(f"  total variance of variant means      : {tot:.4f}")
print(f"  explained by terminus alone (1 bit)  : {v.groupby('terminus').score.transform('mean').var(ddof=1):.4f}"
      f"  ({100*v.groupby('terminus').score.transform('mean').var(ddof=1)/tot:.0f}%)")
print(f"  explained by block (2 bits)          : {v.groupby('block').score.transform('mean').var(ddof=1):.4f}"
      f"  ({100*v.groupby('block').score.transform('mean').var(ddof=1)/tot:.0f}%)")
print()
print("  NB these are percentages of OBSERVED variance, which includes noise.")
print("  Reliable residue-level variance per block is in section 1 (s2_between).")

inv.to_csv(HERE / "signal_inventory.csv", index=False)
print(f"\nwrote {HERE/'signal_inventory.csv'}")
