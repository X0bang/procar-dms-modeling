#!/usr/bin/env python3
"""
P0 — fit the physically-motivated model of MODELING-PLAN.md section 4.1 and put it
through its own falsification gate.

The model form is derived from the data (section 2.3 partial correlations, section 3
leaflet asymmetry), not assumed:

    score ~ b_charge * (charge at each slot)                 # leaflet-SYMMETRIC
          + b_phobN  * (hydrophobicity / depth) on N side    # leaflet-SIGNED
          + b_phobC  * (hydrophobicity / depth) on C side    # sign left to the data
          + b_proN, b_proC * proline                         # helix capping asymmetry
          + block intercepts

~9 parameters, not the 15-25 of plan v1. Depth = residues from the edge of the
invariant hydrophobic core, so the term encodes "how far outside the membrane core
this residue sits", with the membrane pinned by the core rather than by any
submitted window.

THE GATE. Within each block, with residue identity held out entirely (grouped CV),
the model must beat BOTH
   (a) the charge-only baseline, and
   (b) the 95th percentile of a label-permutation null.
If it does not, plan v2's model form is wrong and the project stops here.
"""
import pathlib

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

HERE = pathlib.Path(__file__).resolve().parent
DATA = HERE.parent / "data"
RNG = np.random.default_rng(11)

KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5,
          L=3.8, K=-3.9, M=1.9, F=2.8, P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)
CHG = {a: (1.0 if a in "KR" else (-1.0 if a in "DE" else 0.0)) for a in KD}

# residues from the edge of the invariant core (positions 4-22)
#   N side: ... W1(3) L2(2) T3(1) | core        N-ins: W1(5) X(4) Y(3) L2(2) T3(1)
#   C side:        core | L23(1) L24(2) W25(3)  C-ins: L23(1) L24(2) X(3) Y(4) W25(5)
DEPTH = {"N-ins": (4, 3), "N-sub": (2, 1), "C-ins": (3, 4), "C-sub": (1, 2)}

v = pd.read_csv(DATA / "clean_variants.csv")
v = v[(v.vclass == "Other") & v.block.isin(DEPTH)].copy().reset_index(drop=True)
v["isN"] = v.block.str.startswith("N").astype(float)


def build(df, kind):
    dA = df.block.map(lambda b: DEPTH[b][0]).values.astype(float)
    dB = df.block.map(lambda b: DEPTH[b][1]).values.astype(float)
    chA, chB = df.slotA.map(CHG).values, df.slotB.map(CHG).values
    kdA, kdB = df.slotA.map(KD).values, df.slotB.map(KD).values
    prA = df.slotA.eq("P").values.astype(float)
    prB = df.slotB.eq("P").values.astype(float)
    isN = df.isN.values
    blocks = pd.get_dummies(df.block).astype(float).values

    charge = chA + chB
    if kind == "charge_only":
        return np.column_stack([charge, blocks])
    phob = kdA / dA + kdB / dB
    pro = prA + prB
    return np.column_stack([charge, phob * isN, phob * (1 - isN),
                            pro * isN, pro * (1 - isN), blocks])


def cv_predict(X, y, groups):
    pred = np.zeros_like(y, dtype=float)
    for tr, te in GroupKFold(5).split(X, y, groups):
        m = make_pipeline(StandardScaler(),
                          RidgeCV(alphas=np.logspace(-3, 4, 30))).fit(X[tr], y[tr])
        pred[te] = m.predict(X[te])
    return pred


y = v.score.values
groups = (v.block + "|" + v.slotA).values          # hold out residue-in-block
CEIL = {"N-ins": 0.758, "C-ins": 0.844, "N-sub": 0.700, "C-sub": 0.645}

pred_full = cv_predict(build(v, "full"), y, groups)
pred_chg = cv_predict(build(v, "charge_only"), y, groups)

perm = {b: [] for b in DEPTH}
for _ in range(60):
    yp = RNG.permutation(y)
    pp = cv_predict(build(v, "full"), yp, groups)
    for b in DEPTH:
        m = (v.block == b).values
        perm[b].append(stats.spearmanr(pp[m], yp[m]).statistic)

print("=" * 100)
print("P0 GATE — physically-motivated model (~9 params), within block, residue identity held out")
print("=" * 100)
print(f"{'block':7s} {'n':>4s} {'ceiling':>8s} {'charge-only':>12s} {'full model':>11s} "
      f"{'perm 95th':>10s} {'gate':>14s}")
print("-" * 100)

rows = []
for b in ["N-ins", "C-ins", "N-sub", "C-sub"]:
    m = (v.block == b).values
    r_full = stats.spearmanr(pred_full[m], y[m]).statistic
    r_chg = stats.spearmanr(pred_chg[m], y[m]).statistic
    p95 = np.percentile(perm[b], 95)
    ok = (r_full > r_chg) and (r_full > p95)
    print(f"{b:7s} {m.sum():4d} {CEIL[b]:8.3f} {r_chg:12.3f} {r_full:11.3f} "
          f"{p95:10.3f} {'PASS' if ok else 'fail':>14s}")
    rows.append(dict(block=b, n=int(m.sum()), ceiling=CEIL[b], charge_only=r_chg,
                     full_model=r_full, perm_p95=p95, pass_gate=bool(ok)))

res = pd.DataFrame(rows)
res.to_csv(HERE / "p0_model_gate.csv", index=False)

npass = res.pass_gate.sum()
print()
print("=" * 100)
print(f"VERDICT: {npass} of 4 blocks pass the gate.")
print("=" * 100)
if npass >= 3:
    print("  The model form of section 4.1 survives its own falsification gate in the")
    print("  majority of blocks. Proceed to P1.")
elif npass >= 2:
    print("  Marginal. The form works where the signal is, but not everywhere. Report the")
    print("  per-block result honestly and do not present a single pooled number.")
else:
    print("  GATE TRIPPED. The section 4.1 model form is not supported. Stop and rethink")
    print("  before spending anything further.")

# what the model actually learned, fitted on everything
Xf = build(v, "full")
mdl = make_pipeline(StandardScaler(), RidgeCV(alphas=np.logspace(-3, 4, 30))).fit(Xf, y)
coef = mdl[-1].coef_
names = ["charge(sym)", "phob/depth x N", "phob/depth x C", "Pro x N", "Pro x C"]
print()
print("fitted coefficients on standardised features (sign is the interpretable part):")
for n, c in zip(names, coef[:5]):
    print(f"    {n:18s} {c:+.4f}")
print(f"\nwrote {HERE/'p0_model_gate.csv'}")
