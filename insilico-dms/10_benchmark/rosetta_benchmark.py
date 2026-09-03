#!/usr/bin/env python3
"""
Does RosettaMP / franklin2019, run on the REAL crystal dimer, add anything?

This is the honest test of a tool I had wrongly written off. My earlier argument -
"a symmetric depth potential cannot produce the leaflet sign inversion" - is correct
about the membrane solvation term but does NOT imply Rosetta contributes nothing:
franklin2019 = REF15 + membrane solvation, and REF15 (packing, H-bonds, rotamer
strain, electrostatics) is neither symmetric nor a monotone function of hydrophobicity.

And the setup is much better than I first assumed. PDB 6W9Z is the crystal structure
of proMP C2.1 - the very construct scanned here - so this is not an ideal helix or a
homology model. It also lets Rosetta see something no sequence scale can: packing of
the boundary residues against the partner helix of the designed dimer.

Scope: substitutions only. Insertions change chain length and would need backbone
remodelling, so the 2048 insertion barcodes are out of reach for this method.

The bar: within a block, beat the charge-only baseline and the permutation null.
Anything less means Rosetta adds nothing here, which is a legitimate result.
"""
import pathlib

import numpy as np
import pandas as pd
from scipy import stats

HERE = pathlib.Path(__file__).resolve().parent
ROS = HERE.parent / "04_rosettamp"
RNG = np.random.default_rng(5)

WT = {"N-sub": -109.047, "C-sub": -116.839}       # same protocol, WT residues

d = pd.read_csv(ROS / "ddg_all.tsv", sep="\t",
                names=["block", "label", "rosetta", "observed"], keep_default_na=False,
                na_values=[""])   # "NA" is a real label (Asn-Ala), not a missing value
d["ddG"] = d.rosetta - d.block.map(WT)
d["slotA"] = d.label.str[0]
d["slotB"] = d.label.str[1]

KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5,
          L=3.8, K=-3.9, M=1.9, F=2.8, P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)
CHG = {a: (1.0 if a in "KR" else (-1.0 if a in "DE" else 0.0)) for a in KD}

print("=" * 96)
print("ROSETTA franklin2019 ddG ON THE REAL proMP C2.1 CRYSTAL DIMER (6W9Z)")
print("=" * 96)
print(d.groupby("block").agg(n=("ddG", "size"), ddG_mean=("ddG", "mean"),
                             ddG_sd=("ddG", "std"), ddG_min=("ddG", "min"),
                             ddG_max=("ddG", "max")).round(2).to_string())

print()
print("Spearman against the experimental surface score.")
print("Sign convention: -ddG, so higher = Rosetta says more favourable = expect positive rho.")
print()
print(f"{'block':7s} {'n':>4s} {'rosetta':>9s} {'charge only':>12s} {'|KD|':>8s} {'perm 95th':>10s} {'verdict':>12s}")
print("-" * 96)

rows = []
for b in ["N-sub", "C-sub"]:
    g = d[d.block == b]
    y = g.observed.values
    r_ros = stats.spearmanr(-g.ddG.values, y).statistic
    chg = g.slotA.map(CHG).values + g.slotB.map(CHG).values
    kd = g.slotA.map(KD).values + g.slotB.map(KD).values
    r_chg = stats.spearmanr(chg, y).statistic
    r_kd = stats.spearmanr(kd, y).statistic
    perm = [stats.spearmanr(-g.ddG.values, RNG.permutation(y)).statistic for _ in range(400)]
    p95 = np.percentile(np.abs(perm), 95)
    verdict = "adds signal" if abs(r_ros) > max(abs(r_chg), p95) else "no better"
    print(f"{b:7s} {len(g):4d} {r_ros:+9.3f} {r_chg:+12.3f} {r_kd:+8.3f} "
          f"{p95:10.3f} {verdict:>12s}")
    rows.append(dict(block=b, n=len(g), rho_rosetta=r_ros, rho_charge=r_chg,
                     rho_kd=r_kd, perm_p95=p95))

print()
print("=" * 96)
print("IS ROSETTA JUST RE-DERIVING HYDROPHOBICITY?  partial correlations")
print("=" * 96)
print(f"{'block':7s} {'rosetta | given charge+KD':>28s} {'charge | given rosetta':>26s}")
print("-" * 96)


def prank(x, y, *ctrl):
    r = [stats.rankdata(v) for v in (x, y) + ctrl]
    Z = np.column_stack([np.ones(len(x))] + list(r[2:]))
    ex = r[0] - Z @ np.linalg.lstsq(Z, r[0], rcond=None)[0]
    ey = r[1] - Z @ np.linalg.lstsq(Z, r[1], rcond=None)[0]
    return stats.pearsonr(ex, ey)


for b in ["N-sub", "C-sub"]:
    g = d[d.block == b]
    y = g.observed.values
    chg = g.slotA.map(CHG).values + g.slotB.map(CHG).values
    kd = g.slotA.map(KD).values + g.slotB.map(KD).values
    r1, p1 = prank(-g.ddG.values, y, chg, kd)
    r2, p2 = prank(chg, y, -g.ddG.values, kd)
    print(f"{b:7s} {f'{r1:+.3f} (p={p1:.3f})':>28s} {f'{r2:+.3f} (p={p2:.3f})':>26s}")

print()
print("Also: how much of Rosetta's ddG is just hydrophobicity?")
for b in ["N-sub", "C-sub"]:
    g = d[d.block == b]
    kd = g.slotA.map(KD).values + g.slotB.map(KD).values
    chg = g.slotA.map(CHG).values + g.slotB.map(CHG).values
    print(f"  {b}:  rho(-ddG, KD) = {stats.spearmanr(-g.ddG.values, kd).statistic:+.3f}   "
          f"rho(-ddG, charge) = {stats.spearmanr(-g.ddG.values, chg).statistic:+.3f}")

pd.DataFrame(rows).to_csv(HERE / "rosetta_benchmark.csv", index=False)
d.to_csv(HERE / "rosetta_ddg_vs_exp.csv", index=False)
print(f"\nwrote {HERE/'rosetta_benchmark.csv'}")
