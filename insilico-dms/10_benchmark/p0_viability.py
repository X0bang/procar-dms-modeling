#!/usr/bin/env python3
"""
P0 VIABILITY TEST — is there residue-level signal a sequence model can capture?

This is the decision point for the whole virtual-DMS project. Everything else in
the plan is contingent on the answer.

DESIGN. The library contains four clean two-slot 20x20 combinatorial blocks:
    N-ins   Trp1_Leu2ins   XY      (two inserted residues, extracellular boundary)
    C-ins   Leu24_Trp25ins XY      (two inserted residues, cytoplasmic boundary)
    N-sub   Leu2X + Thr3Y          (compound substitution, extracellular)
    C-sub   Leu23X + Leu24Y        (compound substitution, cytoplasmic)
Only variants with BOTH slots varying are used. Single substitutions at W1/W25
are excluded on purpose: they would map to "both slots empty" and let a model
score by recognising the variant class rather than the chemistry, which is not
what we are testing.

Working within a block removes the N-vs-C offset by construction, so nothing here
can be carried by the one-bit terminus effect that a previous audit showed already
reaches rho=0.453 on the pooled heatmap.

TWO CV REGIMES, because they answer different questions:
  random  - every residue identity appears in training. One-hot IS the upper bound
            for any sequence-based model here, since every descriptor is a function
            of residue identity.
  grouped - a residue identity is held out entirely (grouped on slot A). This is
            what a virtual DMS actually faces: scoring residues nobody measured.
            One-hot is NOT a bound here - it has no coefficient for an unseen
            residue - so physical > one-hot is the property we need, not a bug.

CEILING. Per block, by splitting each variant's barcodes into halves, correlating
the two half-means across variants, and applying Spearman-Brown to project to the
full barcode count. A deterministic predictor is bounded by sqrt(reliability),
not by reliability itself, so the reported ceiling takes the square root.
"""
import pathlib
import re

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import GroupKFold, KFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

D = "/vast/projects/callab_procar_boyue/proCAR-DMS-modeling/raw-data/2026_04_Raw Data/"
HERE = pathlib.Path(__file__).resolve().parent
RNG = np.random.default_rng(0)

AA3to1 = dict(Ala="A", Arg="R", Asn="N", Asp="D", Cys="C", Gln="Q", Glu="E", Gly="G",
              His="H", Ile="I", Leu="L", Lys="K", Met="M", Phe="F", Pro="P", Ser="S",
              Thr="T", Trp="W", Tyr="Y", Val="V")
AA = r"[A-Z][a-z]{2,3}"

# Only scales quoted with confidence and self-checkable are used. The one-hot arm
# is what carries the conclusion; the physical arm is deliberately crude.
KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5,
          L=3.8, K=-3.9, M=1.9, F=2.8, P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)
VOL = dict(A=88.6, R=173.4, N=114.1, D=111.1, C=108.5, Q=143.8, E=138.4, G=60.1,
           H=153.2, I=166.7, L=166.7, K=168.6, M=162.9, F=189.9, P=112.7, S=89.0,
           T=116.1, W=227.8, Y=193.6, V=140.0)
CHG = {a: (1.0 if a in "KR" else (-1.0 if a in "DE" else 0.0)) for a in AA3to1.values()}


def parse(pv):
    """(block, slotA, slotB) for the four clean two-slot blocks, else None."""
    for pref, blk in (("p.Trp1_Leu2ins", "N-ins"), ("p.Leu24_Trp25ins", "C-ins")):
        m = re.fullmatch(rf"{re.escape(pref)}((?:{AA})+)", pv)
        if m:
            r = re.findall(AA, m.group(1))
            if len(r) == 2 and all(x in AA3to1 for x in r):
                return blk, AA3to1[r[0]], AA3to1[r[1]]
            return None
    subs = re.findall(rf"({AA})(\d+)({AA})", pv)
    d = {int(p): a for _, p, a in subs}
    if not all(a in AA3to1 for a in d.values()):
        return None
    if set(d) == {2, 3}:
        return "N-sub", AA3to1[d[2]], AA3to1[d[3]]
    if set(d) == {23, 24}:
        return "C-sub", AA3to1[d[23]], AA3to1[d[24]]
    return None


bc = pd.read_csv(D + "surface_barcode_scores_normalised_filtered.csv")
bc["variant"] = bc.ID.str.split("|").str[0].str.strip()
p = bc.variant.map(parse)
bc = bc[p.notna()].copy()
p = p[p.notna()]
bc["block"] = [x[0] for x in p]
bc["slotA"] = [x[1] for x in p]
bc["slotB"] = [x[2] for x in p]

BLOCKS = ["N-ins", "C-ins", "N-sub", "C-sub"]


def ceiling(df, n_iter=400):
    """sqrt(Spearman-Brown corrected split-half reliability of the variant mean)."""
    g = {v: d.score_norm.values for v, d in df.groupby("variant")}
    multi = [v for v, x in g.items() if len(x) >= 2]
    if len(multi) < 20:
        return np.nan, np.nan, 0
    rs = []
    for _ in range(n_iter):
        a, b = [], []
        for v in multi:
            x = g[v]
            i = RNG.permutation(len(x))
            h = len(x) // 2
            a.append(x[i[:h]].mean())
            b.append(x[i[h:]].mean())
        rs.append(stats.spearmanr(a, b).statistic)
    r = float(np.mean(rs))
    sb = 2 * r / (1 + r)                       # half -> full barcode count
    return float(np.sqrt(max(sb, 0))), float(np.std(rs)), len(multi)


def onehot(d):
    return pd.concat([pd.get_dummies(d.slotA, prefix="A"),
                      pd.get_dummies(d.slotB, prefix="B")], axis=1).astype(float).values


def physical(d):
    cols = []
    for s in ("slotA", "slotB"):
        r = d[s]
        for tbl in (KD, VOL, CHG):
            cols.append(r.map(tbl).astype(float).values)
        cols.append(r.eq("P").astype(float).values)
        cols.append(r.isin(list("FWY")).astype(float).values)
        cols.append(r.eq("G").astype(float).values)
    return np.column_stack(cols)


def run_cv(X, y, splits):
    pred = np.zeros_like(y, dtype=float)
    for tr, te in splits:
        # scaling matters: ridge penalises equally, and volume (~60-228) would
        # otherwise crowd out charge (-1..1), which is the informative feature
        m = make_pipeline(StandardScaler(),
                          RidgeCV(alphas=np.logspace(-3, 4, 30))).fit(X[tr], y[tr])
        pred[te] = m.predict(X[te])
    return stats.spearmanr(pred, y).statistic


print("=" * 104)
print("P0 VIABILITY — clean 20x20 blocks only, within block, evaluated vs each block's own ceiling")
print("=" * 104)
print(f"{'block':7s} {'nvar':>5s} {'ceiling':>8s} | {'1hot-rand':>9s} {'phys-rand':>9s} | "
      f"{'1hot-grp':>8s} {'phys-grp':>8s} | {'%ceil':>6s} {'shuffle':>8s}")
print("-" * 104)

rows = []
for b in BLOCKS:
    dbc = bc[bc.block == b]
    ceil, sd, nmulti = ceiling(dbc)
    d = (dbc.groupby(["variant", "slotA", "slotB"])
         .score_norm.mean().reset_index().rename(columns={"score_norm": "score"}))
    y = d.score.values
    Xo, Xp = onehot(d), physical(d)
    gA = d.slotA.values
    rnd = list(KFold(5, shuffle=True, random_state=0).split(Xo))
    grp = list(GroupKFold(5).split(Xo, y, gA))
    r1r, r2r = run_cv(Xo, y, rnd), run_cv(Xp, y, rnd)
    r1g, r2g = run_cv(Xo, y, grp), run_cv(Xp, y, grp)
    sh = np.mean([run_cv(Xp, RNG.permutation(y), grp) for _ in range(5)])
    print(f"{b:7s} {len(d):5d} {ceil:8.3f} | {r1r:9.3f} {r2r:9.3f} | "
          f"{r1g:8.3f} {r2g:8.3f} | {100*r2g/ceil:5.0f}% {sh:8.3f}")
    rows.append(dict(block=b, n_variants=len(d), n_multi_barcode=nmulti,
                     ceiling=ceil, ceiling_sd=sd, onehot_random=r1r,
                     physical_random=r2r, onehot_grouped=r1g,
                     physical_grouped=r2g, shuffle=float(sh)))

pd.DataFrame(rows).to_csv(HERE / "p0_viability.csv", index=False)

print()
print("VERDICT PER BLOCK — physical-grouped is the number that matters:")
for r in rows:
    v = ("USABLE" if r["physical_grouped"] > 0.25 else
         "WEAK" if r["physical_grouped"] > 0.15 else "NO SIGNAL")
    print(f"  {r['block']:7s} {v:10s} phys-grouped {r['physical_grouped']:+.3f} "
          f"vs ceiling {r['ceiling']:.3f} (shuffle {r['shuffle']:+.3f})")
print(f"\nwrote {HERE/'p0_viability.csv'}")
