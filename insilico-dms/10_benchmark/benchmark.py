#!/usr/bin/env python3
"""
Benchmark in-silico predictors against the experimental proCAR2 boundary DMS.

Every correlation is reported against two reference lines, without which a raw
Spearman is uninterpretable:
  * the NOISE CEILING (split-half reliability of the experiment itself)
  * the CHARGE BASELINE (a single binary feature: is the residue D or E?)
A predictor that does not beat the baseline has added nothing, and no predictor
can exceed the ceiling however good it is.

Sign convention: all predictors are oriented so that HIGHER = predicted better
surface expression, so the expected correlation with the experiment is positive.
"""
import json
import pathlib

import numpy as np
import pandas as pd
from scipy import stats

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
DATA = ROOT / "data"

exp = pd.read_csv(DATA / "exp_heatmap_single_subs.csv")
exp = exp[exp.alt_aa != "*"].copy()
ceil = pd.read_csv(DATA / "exp_noise_ceiling.csv")
CEIL_ALL = float(ceil.loc[ceil.subset == "all 6 positions", "spearman_brown_ceiling"].iloc[0])
CEIL_WELL = float(ceil.loc[ceil.subset == "L2/T3/L23/L24 only", "spearman_brown_ceiling"].iloc[0])

preds = {}

# ---- baseline: negative charge only ---------------------------------------
preds["baseline_not_DE"] = exp.alt_aa.map(lambda a: 0.0 if a in "DE" else 1.0).values
preds["baseline_charge"] = exp.alt_aa.map(
    lambda a: 1.0 if a in "KR" else (-1.0 if a in "DE" else 0.0)).values
kd = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5,
          L=3.8, K=-3.9, M=1.9, F=2.8, P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)
preds["baseline_kyte_doolittle"] = exp.alt_aa.map(kd).values

# ---- Tier 1: dgpred (Hessa / von Heijne) ----------------------------------
p = ROOT / "01_hessa_dstbl" / "dgpred_single_subs_full.csv"
if p.exists():
    dg = pd.read_csv(p)
    dg["key"] = dg.variant
    exp["key"] = exp.ref_aa + exp.protein_pos.astype(str) + exp.alt_aa
    m = exp.merge(dg[["key", "dg_app"]], on="key", how="left")
    assert len(m) == len(exp) and m.dg_app.notna().all(), "dgpred merge incomplete"
    preds["dgpred_insertion_drive"] = (-m.dg_app).values      # more negative dG = better

# ---- Tier 3 / negative control: filled in when those runs land ------------
for name, path, col, sign in [
    ("esm2_llr", ROOT / "02_esm" / "esm2_scores.csv", "esm_llr", +1),
    ("thermompnn_NEGCTRL", ROOT / "03_thermompnn" / "thermompnn_scores.csv", "ddG_pred", -1),
    ("rosetta_franklin2019", ROOT / "04_rosettamp" / "franklin_ddg.csv", "ddG", -1),
]:
    if path.exists():
        t = pd.read_csv(path)
        t["key"] = t.ref_aa + t.protein_pos.astype(str) + t.alt_aa
        exp["key"] = exp.ref_aa + exp.protein_pos.astype(str) + exp.alt_aa
        mm = exp.merge(t[["key", col]], on="key", how="left")
        preds[name] = (sign * mm[col]).values

# ---------------------------------------------------------------- evaluation
WELL = exp.protein_pos.isin([2, 3, 23, 24]).values
NT = (exp.terminus == "N-term").values
CT = (exp.terminus == "C-term").values
y = exp.score_norm.values

rows = []
for name, x in preds.items():
    x = np.asarray(x, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    def rho(mask):
        m = mask & ok
        if m.sum() < 8:
            return np.nan, np.nan
        r = stats.spearmanr(x[m], y[m])
        return r.statistic, r.pvalue
    r_all, p_all = rho(np.ones_like(ok))
    r_well, _ = rho(WELL)
    r_nt, _ = rho(NT)
    r_ct, _ = rho(CT)
    rows.append(dict(predictor=name, n=int(ok.sum()),
                     rho_all=r_all, p_all=p_all,
                     pct_of_ceiling=100 * r_all / CEIL_ALL if np.isfinite(r_all) else np.nan,
                     rho_wellpowered=r_well, rho_Nterm=r_nt, rho_Cterm=r_ct))

res = pd.DataFrame(rows).sort_values("rho_all", ascending=False)
res.to_csv(HERE / "benchmark_correlations.csv", index=False)

print("=" * 96)
print(f"NOISE CEILING: all-6-positions {CEIL_ALL:.3f}   well-powered-4-columns {CEIL_WELL:.3f}")
print("=" * 96)
print(res.round(3).to_string(index=False))

# ---- the harder test: does the predictor reproduce the N/C asymmetry? -----
print("\n" + "=" * 96)
print("N/C ASYMMETRY TEST  (experiment: N-term substitutions score ABOVE C-term)")
print("=" * 96)
yz = (y - y.mean()) / y.std()          # z-score the experiment on the same 114 cells
d_exp = yz[NT].mean() - yz[CT].mean()
print(f"  {'experiment (z-scored)':26s}: N {yz[NT].mean():+.3f}  C {yz[CT].mean():+.3f}   "
      f"diff {d_exp:+.3f}   [raw score units: {y[NT].mean():.3f} vs {y[CT].mean():.3f}]")
for name, x in preds.items():
    x = np.asarray(x, dtype=float)
    xz = (x - np.nanmean(x)) / np.nanstd(x)
    d = np.nanmean(xz[NT]) - np.nanmean(xz[CT])
    verdict = "reproduces" if d > 0.15 else ("MISSES" if d < 0.05 else "weak")
    print(f"  {name:26s}: N {np.nanmean(xz[NT]):+.3f}  C {np.nanmean(xz[CT]):+.3f}   "
          f"diff {d:+.3f}  [{verdict}]")
print("\nNote: this is a z-scored comparison, so it asks about the SHAPE of the "
      "prediction, not its units. A predictor can score a respectable global rho by "
      "calling D/E bad everywhere while completely missing this asymmetry - which is "
      "the actual finding of the experiment.")
