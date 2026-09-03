#!/usr/bin/env python3
"""
Freeze the experimental reference that every in-silico predictor is scored against.

Outputs (all into this directory):
  construct.json              exact sequence + numbering used by every downstream tool
  exp_heatmap_single_subs.csv 6 positions x 20 aa, normalised surface score + support
  exp_noise_ceiling.csv       split-half reproducibility = the maximum attainable rho

The noise ceiling is the single most important number here: a predictor's Spearman
correlation is uninterpretable without it. It is computed by repeatedly splitting the
(barcode x biorep) observations of each variant into two halves and correlating the
two half-means across variants, then applying Spearman-Brown to project to full data.
"""
import json
import re

import numpy as np
import pandas as pd
from scipy import stats

D = "/vast/projects/callab_procar_boyue/proCAR-DMS-modeling/raw-data/2026_04_Raw Data/"
OUT = "/vast/projects/callab_procar_boyue/proCAR-DMS-modeling/insilico-dms/data/"
RNG = np.random.default_rng(0)

TM = "WLTVALILGIFLGTFIAFWVVYLLW"          # positions 1..25, DMS numbering
N_FLANK, C_FLANK = "DPF", "VRS"           # inferred from the deletion rows of the core-collapsed table
MODEL_SEQ = N_FLANK + TM + C_FLANK        # 31 aa, the unit modelled by Rosetta/ESM/ThermoMPNN

json.dump({
    "tm_sequence": TM,
    "tm_length": len(TM),
    "n_flank": N_FLANK,
    "c_flank": C_FLANK,
    "model_sequence": MODEL_SEQ,
    "model_length": len(MODEL_SEQ),
    "dms_pos_to_model_resi": {str(i + 1): i + 1 + len(N_FLANK) for i in range(len(TM))},
    "mutated_positions_dms": [1, 2, 3, 23, 24, 25],
    "insertion_sites_dms": ["Trp1_Leu2", "Leu24_Trp25"],
    "core_never_mutated_dms": [4, 22],
    "topology": "N-terminus extracellular (+z), C-terminus cytoplasmic (-z)",
}, open(OUT + "construct.json", "w"), indent=2)

AA3to1 = dict(Ala="A", Arg="R", Asn="N", Asp="D", Cys="C", Gln="Q", Glu="E", Gly="G",
              His="H", Ile="I", Leu="L", Lys="K", Met="M", Phe="F", Pro="P", Ser="S",
              Thr="T", Trp="W", Tyr="Y", Val="V", Stop="*")

# ---------------------------------------------------------------- reference heatmap
sub = pd.read_csv(D + "surface_dms_single_substitution_scores.csv")
sub["ref_aa"] = sub.ref_aa3.map(AA3to1)
sub["alt_aa"] = sub.alt_aa3.map(AA3to1)
sub["model_resi"] = sub.protein_pos + len(N_FLANK)
for p, r in zip(sub.protein_pos, sub.ref_aa):
    assert TM[p - 1] == r, f"position {p}: table says {r}, sequence says {TM[p-1]}"

hm = sub[["terminus", "protein_pos", "model_resi", "ref_aa", "alt_aa",
          "score_norm", "n_barcodes"]].copy()
hm = hm.sort_values(["protein_pos", "alt_aa"])
hm.to_csv(OUT + "exp_heatmap_single_subs.csv", index=False)

print(f"reference heatmap: {len(hm)} cells "
      f"({hm.protein_pos.nunique()} positions x {hm.alt_aa.nunique()} residues)")
print("  support per position (median barcodes/cell):")
print(hm.groupby(["terminus", "protein_pos", "ref_aa"]).n_barcodes
        .agg(["median", "min", "sum"]).to_string())

# ---------------------------------------------------------------- noise ceiling
br = pd.read_csv(D + "surface_barcode_scores_by_biorep_filtered.csv")
norm = pd.read_csv(D + "surface_barcode_scores_normalised_filtered.csv")
# put the per-biorep raw scores onto the same normalised scale as the heatmap
stop_m = norm.loc[norm.variant_class == "Early STOP", "mean_score"].mean()
sy_m = norm.loc[norm.variant_class == "SY", "mean_score"].mean()
br["score_n"] = (br.score - stop_m) / (sy_m - stop_m)
br["pv"] = br.ID.str.split("|").str[0].str.strip()


def single_sub(pv):
    m = re.fullmatch(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})", pv)
    if not m:
        return None
    return int(m.group(2)), AA3to1.get(m.group(3))


br["cell"] = br.pv.map(single_sub)
ss = br[br.cell.notna()].copy()
print(f"\nsingle-substitution observations: {len(ss)} "
      f"(barcode x biorep) over {ss.cell.nunique()} cells")


def split_half(df, n_iter=400):
    rhos = []
    for _ in range(n_iter):
        a, b = [], []
        for _, g in df.groupby("cell"):
            if len(g) < 2:
                continue
            idx = RNG.permutation(len(g))
            h = len(g) // 2
            a.append(g.score_n.values[idx[:h]].mean())
            b.append(g.score_n.values[idx[h:]].mean())
        if len(a) > 5:
            rhos.append(stats.spearmanr(a, b).statistic)
    r = float(np.mean(rhos))
    return r, float(np.std(rhos)), 2 * r / (1 + r), len(a)   # Spearman-Brown corrected


rows = []
r, sd, sb, ncell = split_half(ss)
rows.append(("all 6 positions", ncell, r, sd, sb))
well = ss[ss.cell.map(lambda c: c[0] in (2, 3, 23, 24))]
r, sd, sb, ncell = split_half(well)
rows.append(("L2/T3/L23/L24 only", ncell, r, sd, sb))

ceil = pd.DataFrame(rows, columns=["subset", "n_cells", "split_half_rho",
                                   "sd_over_iterations", "spearman_brown_ceiling"])
ceil.to_csv(OUT + "exp_noise_ceiling.csv", index=False)
print("\n=== NOISE CEILING (max attainable Spearman for any predictor) ===")
print(ceil.round(3).to_string(index=False))
print("\ninterpretation: a predictor scoring rho = 0.5 against a ceiling of 0.65 has "
      "captured ~77% of the reproducible signal, not 50%.")
