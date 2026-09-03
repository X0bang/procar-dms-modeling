#!/usr/bin/env python3
"""
ESM zero-shot scoring of the 114 single substitutions in the proCAR2 DMS.

Score = masked-marginal log-odds, log p(mut | context) - log p(wt | context)
(Meier et al. 2021). Higher = predicted more tolerated.

MODEL SIZE IS PROBABLY NOT THE BOTTLENECK, so this script runs several models and
lets the data settle the question rather than asserting an answer:
  * the input is a 31-residue isolated peptide, far out of ESM's training regime
    (full-length UniRef proteins) -- a context problem that more parameters do not fix;
  * the experimental signal is charge/topology driven (positive-inside), which is
    physics ESM has no explicit access to;
  * for variant effects the community protocol is an ESM-1v 5-model ensemble, not
    the largest ESM-2.
If 650M, 3B and the ESM-1v ensemble all land in the same place, size is settled.

CAVEAT kept with the numbers: ESM is the "mismatched physics" end of the predictor
panel. Read it against the charge baseline and the noise ceiling, never alone.

Usage:
  python score_esm.py --models esm2_t33_650M_UR50D
  python score_esm.py --models esm2_t33_650M_UR50D esm2_t36_3B_UR50D \
                               esm1v_t33_650M_UR90S_1 ... --device cuda
"""
import argparse
import json
import pathlib

import pandas as pd
import torch
import esm

HERE = pathlib.Path(__file__).resolve().parent
DATA = HERE.parent / "data"

ESM1V = [f"esm1v_t33_650M_UR90S_{i}" for i in range(1, 6)]

ap = argparse.ArgumentParser()
ap.add_argument("--models", nargs="+", default=["esm2_t33_650M_UR50D"],
                help="use the literal token 'esm1v_ensemble' to expand to all five ESM-1v models")
ap.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
ap.add_argument("--out", default=str(HERE / "esm2_scores.csv"))
args = ap.parse_args()

models = []
for m in args.models:
    models.extend(ESM1V if m == "esm1v_ensemble" else [m])

cons = json.load(open(DATA / "construct.json"))
SEQ = cons["model_sequence"]          # 31 aa: DPF + 25-aa TM + VRS
OFFSET = len(cons["n_flank"])         # DMS position p -> SEQ index p-1+OFFSET

hm = pd.read_csv(DATA / "exp_heatmap_single_subs.csv")
hm = hm[hm.alt_aa != "*"].copy()
positions = sorted(hm.protein_pos.unique())

print(f"device={args.device}  models={len(models)}  sequence={SEQ} ({len(SEQ)} aa)")
if args.device == "cuda":
    print(f"  GPU: {torch.cuda.get_device_name(0)}  torch {torch.__version__}")

per_model = {}
for name in models:
    model, alphabet = esm.pretrained.__dict__[name]()
    model = model.eval().to(args.device)
    bc = alphabet.get_batch_converter()

    logits_at = {}
    with torch.no_grad():
        for p in positions:
            i = p - 1 + OFFSET
            masked = SEQ[:i] + "<mask>" + SEQ[i + 1:]
            _, _, toks = bc([("x", masked)])
            out = model(toks.to(args.device))["logits"]
            logits_at[p] = torch.log_softmax(out[0, i + 1].float(), dim=-1).cpu()

    col = []
    for r in hm.itertuples():
        lp = logits_at[r.protein_pos]
        col.append(float(lp[alphabet.get_idx(r.alt_aa)] - lp[alphabet.get_idx(r.ref_aa)]))
    per_model[name] = col
    print(f"  {name}: scored {len(col)} substitutions")

    del model
    if args.device == "cuda":
        torch.cuda.empty_cache()

out = hm[["terminus", "protein_pos", "ref_aa", "alt_aa"]].copy()
for name, col in per_model.items():
    out[name] = col
# the headline column consumed by the benchmark: mean over whatever was run
out["esm_llr"] = out[list(per_model)].mean(axis=1)
out.to_csv(args.out, index=False)
print(f"\nwrote {args.out}")

if len(per_model) > 1:
    print("\nbetween-model agreement (Spearman) -- if these are all high, model size is "
          "not the limiting factor:")
    print(out[list(per_model)].corr(method="spearman").round(3).to_string())
