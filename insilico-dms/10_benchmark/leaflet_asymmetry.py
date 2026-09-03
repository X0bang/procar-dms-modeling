#!/usr/bin/env python3
"""
Characterise the leaflet sign inversion — the one robust, well-powered, mechanistically
interesting result in this dataset, and the fact that dictates what model form can work.

Claim under test: the effect of residue hydrophobicity on surface expression has
OPPOSITE SIGN at the two boundaries of the same helix.

This matters beyond being a result. A depth-dependent transfer potential — the class
of model the previous plan was built on — is a monotone function of hydrophobicity and
is symmetric about the bilayer midplane. Such a model cannot produce opposite signs at
the two leaflets, no matter how it is calibrated. If the inversion is real, that whole
model class is excluded a priori.

Built on data/clean_variants.csv, which fixes the nonsense-variant misclassification in
the delivered pipeline.
"""
import pathlib

import numpy as np
import pandas as pd
from scipy import stats

HERE = pathlib.Path(__file__).resolve().parent
DATA = HERE.parent / "data"
RNG = np.random.default_rng(0)

KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5,
          L=3.8, K=-3.9, M=1.9, F=2.8, P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)
CHG = {a: (1.0 if a in "KR" else (-1.0 if a in "DE" else 0.0)) for a in KD}

v = pd.read_csv(DATA / "clean_variants.csv")
v = v[(v.vclass == "Other") & v.block.isin(["N-ins", "C-ins", "N-sub", "C-sub"])].copy()

print("=" * 92)
print("1.  PER-RESIDUE PROFILES BY SLOT, and their correlation with hydrophobicity")
print("=" * 92)
print("    Each row pools every variant carrying that residue in that slot, so the")
print("    partner slot is averaged over and cannot drive the correlation.")
print()
print(f"{'block':7s} {'slot':5s} {'n_res':>5s} {'rho(KD)':>9s} {'95% CI':>18s} "
      f"{'rho(charge)':>12s} {'p(KD)':>8s}")
print("-" * 92)

rows = []
for b in ["N-ins", "N-sub", "C-ins", "C-sub"]:
    for slot in ("slotA", "slotB"):
        d = v[v.block == b]
        prof = d.groupby(slot).agg(score=("score", "mean"), n=("score", "size"))
        prof = prof[prof.n >= 4]
        if len(prof) < 10:
            continue
        aa = prof.index.to_series()
        kd = aa.map(KD).values
        ch = aa.map(CHG).values
        y = prof.score.values
        r = stats.spearmanr(kd, y)
        boot = [stats.spearmanr(kd[i], y[i]).statistic
                for i in (RNG.integers(0, len(y), len(y)) for _ in range(2000))]
        lo, hi = np.nanpercentile(boot, [2.5, 97.5])
        rc = stats.spearmanr(ch, y).statistic
        print(f"{b:7s} {slot[-1]:5s} {len(prof):5d} {r.statistic:+9.3f} "
              f"{f'[{lo:+.2f}, {hi:+.2f}]':>18s} {rc:+12.3f} {r.pvalue:8.3f}")
        rows.append(dict(block=b, slot=slot[-1], n_res=len(prof), rho_kd=r.statistic,
                         ci_lo=lo, ci_hi=hi, rho_charge=rc, p_kd=r.pvalue))

res = pd.DataFrame(rows)
res.to_csv(HERE / "leaflet_asymmetry.csv", index=False)

print()
print("=" * 92)
print("2.  IS THE SIGN INVERSION SIGNIFICANT?  N-leaflet vs C-leaflet, pooled over slots")
print("=" * 92)
nk = res[res.block.str.startswith("N")].rho_kd
ck = res[res.block.str.startswith("C")].rho_kd
print(f"    N-leaflet (extracellular) mean rho(KD) = {nk.mean():+.3f}   "
      f"individual: {[round(x,3) for x in nk]}")
print(f"    C-leaflet (cytoplasmic)   mean rho(KD) = {ck.mean():+.3f}   "
      f"individual: {[round(x,3) for x in ck]}")
print(f"    difference = {ck.mean()-nk.mean():+.3f}")
u = stats.mannwhitneyu(nk, ck)
print(f"    Mann-Whitney on the 4 vs 4 slot estimates: p = {u.pvalue:.3f} "
      f"(n is tiny; the per-slot CIs above carry the evidence)")

print()
print("=" * 92)
print("3.  WHAT THIS EXCLUDES")
print("=" * 92)
print("""    A depth-dependent transfer potential f(residue, |z|) is
      (i) a monotone function of hydrophobicity, and
      (ii) symmetric about the bilayer midplane.
    Either property alone forbids opposite signs at the two leaflets. So the entire
    class - Hessa/dgpred, dsTbL used symmetrically, Wimley-White used symmetrically,
    Rosetta fa_water_to_bilayer - cannot fit this data whatever the calibration.

    What is NOT excluded: any descriptor that is explicitly LEAFLET-SIGNED, e.g.
      * signed z (which side of the midplane), not |z|
      * charge x leaflet (positive-inside / negative-outside)
      * co-translational asymmetry terms that treat the N-flank (already translocated)
        differently from the C-flank (still engaged with ribosome/translocon)
    Any viable model must contain at least one such term. This is a hard structural
    constraint on the model, derived from data rather than assumed.""")
print(f"\nwrote {HERE/'leaflet_asymmetry.csv'}")
