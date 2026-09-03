#!/usr/bin/env python3
"""
Produce the virtual DMS: predicted scores for all 4 x 400 boundary designs,
including the ~32% of cells the experiment never measured.

Model: the 9-parameter form of MODELING-PLAN.md 4.1, which passed its falsification
gate in 4/4 blocks and transfers between insertion and substitution edits
(rho 0.28-0.45 out of sample).

SCOPE, restated because it governs how this output may be used:
  * valid for THIS construct's boundary, with the hydrophobic core held fixed;
  * NOT transferable to a different core sequence - those parameters are not
    identifiable from this library;
  * blind to oligomeric assembly - the flow readout counts chains at the surface.

Deliverable is a ranked design list plus a wet-lab panel split three ways:
exploit (high mean, well measured), falsify (predicted bad - without these the
model can never be refuted), and inform (highest uncertainty).
"""
import pathlib

import numpy as np
import pandas as pd
from sklearn.linear_model import RidgeCV
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

HERE = pathlib.Path(__file__).resolve().parent
DATA = HERE.parent / "data"
RNG = np.random.default_rng(3)

AA1 = "ACDEFGHIKLMNPQRSTVWY"
KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5,
          L=3.8, K=-3.9, M=1.9, F=2.8, P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)
CHG = {a: (1.0 if a in "KR" else (-1.0 if a in "DE" else 0.0)) for a in AA1}
DEPTH = {"N-ins": (4, 3), "N-sub": (2, 1), "C-ins": (3, 4), "C-sub": (1, 2)}


def design(df):
    dA = df.block.map(lambda b: DEPTH[b][0]).values.astype(float)
    dB = df.block.map(lambda b: DEPTH[b][1]).values.astype(float)
    isN = df.block.str.startswith("N").values.astype(float)
    ch = df.slotA.map(CHG).values + df.slotB.map(CHG).values
    ph = df.slotA.map(KD).values / dA + df.slotB.map(KD).values / dB
    pr = df.slotA.eq("P").values.astype(float) + df.slotB.eq("P").values.astype(float)
    blk = pd.get_dummies(pd.Categorical(df.block, categories=list(DEPTH))).astype(float).values
    return np.column_stack([ch, ph * isN, ph * (1 - isN), pr * isN, pr * (1 - isN), blk])


obs = pd.read_csv(DATA / "clean_variants.csv")
obs = obs[(obs.vclass == "Other") & obs.block.isin(DEPTH)].copy()

# full design space: 4 blocks x 20 x 20
grid = pd.DataFrame([(b, a, c) for b in DEPTH for a in AA1 for c in AA1],
                    columns=["block", "slotA", "slotB"])

Xtr, ytr = design(obs), obs.score.values
mdl = make_pipeline(StandardScaler(), RidgeCV(alphas=np.logspace(-3, 4, 30))).fit(Xtr, ytr)
grid["pred"] = mdl.predict(design(grid))

# uncertainty by bootstrapping the training variants
boot = []
for _ in range(300):
    i = RNG.integers(0, len(obs), len(obs))
    m = make_pipeline(StandardScaler(),
                      RidgeCV(alphas=np.logspace(-3, 4, 30))).fit(Xtr[i], ytr[i])
    boot.append(m.predict(design(grid)))
boot = np.array(boot)
grid["pred_sd"] = boot.std(axis=0)

key = obs.set_index(["block", "slotA", "slotB"])
idx = pd.MultiIndex.from_frame(grid[["block", "slotA", "slotB"]])
grid["measured"] = key.score.reindex(idx).values
grid["n_barcodes"] = key.n_barcodes.reindex(idx).values.astype("float")

print("=" * 92)
print("VIRTUAL DMS — 4 blocks x 400 designs")
print("=" * 92)
print(f"  total cells         : {len(grid)}")
print(f"  measured            : {grid.measured.notna().sum()} "
      f"({100*grid.measured.notna().mean():.0f}%)")
print(f"  predicted only      : {grid.measured.isna().sum()} "
      f"({100*grid.measured.isna().mean():.0f}%)")
print()
print(grid.groupby("block").agg(measured=("measured", lambda s: s.notna().sum()),
                                unmeasured=("measured", lambda s: s.isna().sum()),
                                pred_mean=("pred", "mean"),
                                pred_sd=("pred_sd", "mean")).round(3).to_string())

print()
print("=" * 92)
print("WET-LAB PANEL — three purposes, 8 designs each")
print("=" * 92)
un = grid[grid.measured.isna()].copy()
panel = []
for b in DEPTH:
    d = un[un.block == b]
    panel.append(d.nlargest(2, "pred").assign(purpose="exploit"))
    panel.append(d.nsmallest(2, "pred").assign(purpose="falsify"))
    panel.append(d.nlargest(2, "pred_sd").assign(purpose="inform"))
panel = pd.concat(panel)
for pur in ["exploit", "falsify", "inform"]:
    d = panel[panel.purpose == pur]
    why = {"exploit": "predicted best - the actual candidates",
           "falsify": "predicted worst - WITHOUT THESE THE MODEL CANNOT BE REFUTED",
           "inform": "highest uncertainty - most informative for the next round"}[pur]
    print(f"\n  {pur.upper()}  ({why})")
    for r in d.itertuples():
        print(f"    {r.block:7s} {r.slotA}{r.slotB}   pred {r.pred:+.3f} +/- {r.pred_sd:.3f}")

grid.to_csv(HERE / "virtual_dms_grid.csv", index=False)
panel.to_csv(HERE / "virtual_dms_panel.csv", index=False)
print(f"\nwrote {HERE/'virtual_dms_grid.csv'} and virtual_dms_panel.csv")
print("\nSCOPE: this construct's boundary only, core held fixed, blind to oligomerisation.")
print("""
WARNING ON THE ERROR BARS. pred_sd is PARAMETER uncertainty only - the spread of the
fit when training variants are resampled. It is ~0.02 and badly understates how far a
single prediction can be from a future measurement, because it excludes (i) the
irreducible measurement noise of the assay, whose per-variant SD is ~0.12-0.14, and
(ii) uncertainty in the model FORM itself. A prediction interval for a new measurement
is roughly +/-0.25, i.e. an order of magnitude wider than pred_sd. Use pred_sd only to
RANK designs by how well-determined they are, never as a confidence interval.""")
