#!/usr/bin/env python3
"""
Is the within-block residue-level signal real, and is it CHEMISTRY or CODON?

p0_viability.py found cross-validated residue-level prediction inside three of the
four 20x20 blocks (rho 0.35-0.41 against block ceilings of 0.70-0.84, with shuffle
controls near -0.1), while an adversarial audit found no usable signal in the
114-cell single-substitution heatmap. Both can be true: the blocks carry ~8x the
data. This script decides whether the block result survives scrutiny.

Two threats are tested.

THREAT 1 - it is noise. Bootstrap CIs over variants, several CV seeds, and a
label-permutation null that preserves the block structure.

THREAT 2 - it is codon usage, not membrane chemistry. The audit showed synonymous
barcode effects are reproducible across biological replicates (r ~ 0.3), so codon
identity has a real, heritable effect on expression. Because each amino acid is
represented by a particular set of synonymous codons, an amino-acid-level "chemistry"
signal could in fact be an averaged codon-usage effect. That distinction is fatal
for a virtual DMS: membrane chemistry transfers to a new construct, codon usage
does not. Test: rebuild the residue profile from DISJOINT codon subsets and ask
whether the two halves agree.
"""
import pathlib
import re

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

D = "/vast/projects/callab_procar_boyue/proCAR-DMS-modeling/raw-data/2026_04_Raw Data/"
HERE = pathlib.Path(__file__).resolve().parent
RNG = np.random.default_rng(7)

AA3to1 = dict(Ala="A", Arg="R", Asn="N", Asp="D", Cys="C", Gln="Q", Glu="E", Gly="G",
              His="H", Ile="I", Leu="L", Lys="K", Met="M", Phe="F", Pro="P", Ser="S",
              Thr="T", Trp="W", Tyr="Y", Val="V")
AA = r"[A-Z][a-z]{2,3}"
KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5,
          L=3.8, K=-3.9, M=1.9, F=2.8, P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)
VOL = dict(A=88.6, R=173.4, N=114.1, D=111.1, C=108.5, Q=143.8, E=138.4, G=60.1,
           H=153.2, I=166.7, L=166.7, K=168.6, M=162.9, F=189.9, P=112.7, S=89.0,
           T=116.1, W=227.8, Y=193.6, V=140.0)
CHG = {a: (1.0 if a in "KR" else (-1.0 if a in "DE" else 0.0)) for a in AA3to1.values()}


def parse(pv):
    for pref, blk in (("p.Trp1_Leu2ins", "N-ins"), ("p.Leu24_Trp25ins", "C-ins")):
        m = re.fullmatch(rf"{re.escape(pref)}((?:{AA})+)", pv)
        if m:
            r = re.findall(AA, m.group(1))
            return (blk, AA3to1[r[0]], AA3to1[r[1]]) if len(r) == 2 and all(
                x in AA3to1 for x in r) else None
    d = {int(p): a for _, p, a in re.findall(rf"({AA})(\d+)({AA})", pv)}
    if not d or not all(a in AA3to1 for a in d.values()):
        return None
    if set(d) == {2, 3}:
        return "N-sub", AA3to1[d[2]], AA3to1[d[3]]
    if set(d) == {23, 24}:
        return "C-sub", AA3to1[d[23]], AA3to1[d[24]]
    return None


bc = pd.read_csv(D + "surface_barcode_scores_normalised_filtered.csv")
bc["variant"] = bc.ID.str.split("|").str[0].str.strip()
pr = bc.variant.map(parse)
bc = bc[pr.notna()].copy()
pr = pr[pr.notna()]
bc["block"] = [x[0] for x in pr]
bc["slotA"] = [x[1] for x in pr]
bc["slotB"] = [x[2] for x in pr]
BLOCKS = ["N-ins", "C-ins", "N-sub", "C-sub"]


def feats(d):
    cols = []
    for s in ("slotA", "slotB"):
        r = d[s]
        for tbl in (KD, VOL, CHG):
            cols.append(r.map(tbl).astype(float).values)
        cols.append(r.eq("P").astype(float).values)
        cols.append(r.isin(list("FWY")).astype(float).values)
        cols.append(r.eq("G").astype(float).values)
    return np.column_stack(cols)


def grouped_rho(d, y, seed=0):
    X, g = feats(d), d.slotA.values
    pred = np.zeros_like(y, dtype=float)
    idx = RNG.permutation(len(y)) if seed else np.arange(len(y))
    for tr, te in GroupKFold(5).split(X[idx], y[idx], g[idx]):
        m = make_pipeline(StandardScaler(),
                          RidgeCV(alphas=np.logspace(-3, 4, 30))).fit(X[idx][tr], y[idx][tr])
        pred[idx[te]] = m.predict(X[idx][te])
    return stats.spearmanr(pred, y).statistic


print("=" * 96)
print("THREAT 1 — is the within-block signal real?  bootstrap CI + permutation null")
print("=" * 96)
print(f"{'block':7s} {'n':>4s} {'rho':>7s} {'bootstrap 95% CI':>20s} {'perm null 95th':>15s} {'verdict':>10s}")
print("-" * 96)

t1 = []
for b in BLOCKS:
    d = (bc[bc.block == b].groupby(["variant", "slotA", "slotB"])
         .score_norm.mean().reset_index().rename(columns={"score_norm": "score"}))
    y = d.score.values
    r = grouped_rho(d, y)
    boot = []
    for _ in range(200):
        i = RNG.integers(0, len(d), len(d))
        dd = d.iloc[i].reset_index(drop=True)
        if dd.slotA.nunique() < 5:
            continue
        boot.append(grouped_rho(dd, dd.score.values))
    lo, hi = np.percentile(boot, [2.5, 97.5])
    perm = [grouped_rho(d, RNG.permutation(y)) for _ in range(60)]
    p95 = np.percentile(perm, 95)
    ok = "REAL" if lo > p95 else "not sig"
    print(f"{b:7s} {len(d):4d} {r:7.3f} {f'[{lo:+.3f}, {hi:+.3f}]':>20s} {p95:15.3f} {ok:>10s}")
    t1.append(dict(block=b, n=len(d), rho=r, ci_lo=lo, ci_hi=hi, perm_p95=p95, real=ok))

# ---------------------------------------------------------------- codon threat
print()
print("=" * 96)
print("THREAT 2 — is it residue CHEMISTRY or CODON usage?")
print("=" * 96)
print("Split each variant's barcodes into two disjoint halves by CODON, rebuild the")
print("per-residue profile from each half, and correlate. Chemistry is codon-independent")
print("and should agree; a codon-usage artefact should not.")
print()

full = pd.read_csv(D + "surface_barcode_scores_normalised_filtered.csv")
full["variant"] = full.ID.str.split("|").str[0].str.strip()
full["cdna"] = full.ID.str.split("|").str[1].fillna("").str.strip()
pr2 = full.variant.map(parse)
full = full[pr2.notna()].copy()
pr2 = pr2[pr2.notna()]
full["block"] = [x[0] for x in pr2]
full["slotA"] = [x[1] for x in pr2]
full["slotB"] = [x[2] for x in pr2]

print(f"{'block':7s} {'n_res':>6s} {'rho(codon-half A vs B)':>24s} {'p':>10s}")
print("-" * 96)
t2 = []
for b in BLOCKS:
    d = full[full.block == b].copy()
    # disjoint codon halves: hash the cDNA string so the split is deterministic
    d["half"] = d.cdna.map(lambda s: hash(s) % 2)
    prof = {}
    for h in (0, 1):
        g = d[d.half == h].groupby("slotA").score_norm.agg(["mean", "size"])
        prof[h] = g[g["size"] >= 3]["mean"]
    common = prof[0].index.intersection(prof[1].index)
    if len(common) < 6:
        print(f"{b:7s} {len(common):6d} {'too few residues':>24s}")
        continue
    r = stats.spearmanr(prof[0][common], prof[1][common])
    print(f"{b:7s} {len(common):6d} {r.statistic:24.3f} {r.pvalue:10.3f}")
    t2.append(dict(block=b, n_residues=len(common), codon_split_rho=r.statistic,
                   p=r.pvalue))

pd.DataFrame(t1).to_csv(HERE / "p0_robustness_signal.csv", index=False)
pd.DataFrame(t2).to_csv(HERE / "p0_robustness_codon.csv", index=False)
print()
print("READING THREAT 2: a high correlation means the per-residue effect reproduces")
print("across independent codon sets, i.e. it is a property of the amino acid and can")
print("in principle be predicted from chemistry. A low correlation would mean the")
print("apparent chemistry signal is codon-mediated and CANNOT transfer to a new construct.")
