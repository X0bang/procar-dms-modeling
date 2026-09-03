#!/usr/bin/env python3
"""
The decisive test: does dgpred explain the WELL-POWERED parts of the DMS?

The 6x20 substitution heatmap has a split-half noise ceiling of only 0.617 with
1-3 barcodes per cell, so a null result there is ambiguous between
  (a) the insertion/hydrophobicity axis genuinely does not drive the phenotype, and
  (b) the heatmap is simply too noisy to detect anything.

This script removes that ambiguity by scoring dgpred against the parts of the
library that carry real statistical weight: 626 insertion variants and 778
substitution variants, aggregated to the protein-variant level, plus the
position-wise gradient that thousands of barcodes support.
"""
import pathlib

import numpy as np
import pandas as pd
from scipy import stats

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
D = "/vast/projects/callab_procar_boyue/proCAR-DMS-modeling/raw-data/2026_04_Raw Data/"

dg = pd.read_csv(ROOT / "01_hessa_dstbl" / "dgpred_all_full.csv")
dg["drive"] = -dg.dg_app                       # higher = easier insertion

norm = pd.read_csv(D + "surface_barcode_scores_normalised_filtered.csv")
norm["variant"] = norm.ID.str.split("|").str[0].str.strip()
exp = (norm.groupby("variant")
       .agg(score=("score_norm", "mean"), n_barcodes=("score_norm", "size"))
       .reset_index())

m = exp.merge(dg[["variant", "drive", "dg_app"]], on="variant", how="inner")
m["kind"] = np.where(m.variant.str.contains("ins"), "insertion", "substitution")
m["terminus"] = np.where(
    m.variant.str.contains("Trp1_Leu2ins") |
    m.variant.str.extract(r"[A-Z][a-z]{2}(\d+)")[0].astype(float).le(3).fillna(False),
    "N-term", "C-term")

print("=" * 90)
print(f"matched {len(m)} protein variants "
      f"({m.n_barcodes.sum()} barcodes, vs 114 cells / 280 barcodes in the heatmap)")
print("=" * 90)
print(m.groupby(["kind", "terminus"]).agg(
    n_variants=("score", "size"), n_barcodes=("n_barcodes", "sum"),
    exp_mean=("score", "mean"), dgpred_mean=("dg_app", "mean")).round(3).to_string())

print("\n--- Spearman(dgpred insertion drive, experimental surface score) ---")
for label, sub in [("ALL", m),
                   ("insertions", m[m.kind == "insertion"]),
                   ("substitutions", m[m.kind == "substitution"]),
                   ("insertions N-term", m[(m.kind == "insertion") & (m.terminus == "N-term")]),
                   ("insertions C-term", m[(m.kind == "insertion") & (m.terminus == "C-term")]),
                   ("well-replicated (>=3 bc)", m[m.n_barcodes >= 3])]:
    if len(sub) < 10:
        continue
    r = stats.spearmanr(sub.drive, sub.score)
    print(f"  {label:26s} n={len(sub):4d}  rho={r.statistic:+.3f}  p={r.pvalue:.2e}")

# ---- does dgpred see the N/C asymmetry that dominates the experiment? --------
print("\n--- N/C asymmetry (the experiment's strongest, best-powered signal) ---")
for name, col in [("experiment (score)", "score"), ("dgpred (dG_app)", "dg_app")]:
    n = m.loc[m.terminus == "N-term", col]
    c = m.loc[m.terminus == "C-term", col]
    d = stats.mannwhitneyu(n, c)
    print(f"  {name:20s}: N {n.mean():+.3f} (n={len(n)})  C {c.mean():+.3f} (n={len(c)})  "
          f"diff {n.mean()-c.mean():+.3f}  MWU p={d.pvalue:.1e}")

# ---- insertion length: the experiment says N-term insertions are FREE --------
print("\n--- insertion length effect ---")
ins = m[m.kind == "insertion"].copy()
ins["n_inserted"] = ins.variant.str.count(r"[A-Z][a-z]{2}") - 2
wt_dg = float(dg.loc[dg.variant == "WT", "dg_app"].iloc[0])
print(f"  WT dG_app = {wt_dg:+.3f}")
print(ins.groupby(["terminus", "n_inserted"]).agg(
    n=("score", "size"), exp_score=("score", "mean"),
    dgpred=("dg_app", "mean")).round(3).to_string())

m.to_csv(HERE / "fulllib_dgpred_vs_exp.csv", index=False)
print(f"\nwrote {HERE / 'fulllib_dgpred_vs_exp.csv'}")
