#!/usr/bin/env python3
"""
Score proCAR2 DMS variants with the dgpred server (Hessa/von Heijne biological
hydrophobicity scale, Bernsel et al. 2008 PNAS implementation).

WHY THE SERVER AND NOT A REIMPLEMENTATION
The position-dependent parameters of the Hessa model are easy to get subtly wrong
in a way that produces plausible-looking but false numbers. The server is the
authoritative implementation and it is reachable without a password (the "password
protected" notice on the site root is a stale 2007 page; index.php is live).
Verified by regression against the four values the MD subproject already has:
    T1 -3.277  T2 -2.103  T3 -5.006  T4 -5.867
reproduced exactly. `selftest` below re-runs that check.

BEING A GOOD CITIZEN
This is a small academic server. Requests are batched (many FASTA records per
POST), rate-limited, and cached to disk so a re-run costs zero requests.

Usage:
  python score_dgpred.py selftest
  python score_dgpred.py score --set single_subs        # 114 cells, the heatmap
  python score_dgpred.py score --set all                # + insertions + double subs
"""
import argparse
import json
import pathlib
import re
import sys
import time
import urllib.parse
import urllib.request

HERE = pathlib.Path(__file__).resolve().parent
DATA = HERE.parent / "data"
CACHE = HERE / "dgpred_cache.json"
URL = "https://dgpred.cbr.su.se/results.php?program=TMpred"

BATCH = 60          # FASTA records per request
DELAY = 3.0         # seconds between requests

AA3to1 = dict(Ala="A", Arg="R", Asn="N", Asp="D", Cys="C", Gln="Q", Glu="E", Gly="G",
              His="H", Ile="I", Leu="L", Lys="K", Met="M", Phe="F", Pro="P", Ser="S",
              Thr="T", Trp="W", Tyr="Y", Val="V", Stop="*")


def post(fasta: str, with_length=True, allow_sub=False) -> str:
    boundary = "----dgpred7f3a"
    parts = [("seq", fasta)]
    if with_length:
        parts.append(("with_length", "on"))
    if allow_sub:
        parts.append(("allow_sub", "on"))
    body = ""
    for k, v in parts:
        body += (f"--{boundary}\r\nContent-Disposition: form-data; name=\"{k}\"\r\n\r\n{v}\r\n")
    body += f"--{boundary}--\r\n"
    req = urllib.request.Request(
        URL, data=body.encode(),
        headers={"Content-Type": f"multipart/form-data; boundary={boundary}",
                 "User-Agent": "proCAR-DMS-modeling/1.0 (academic use)"})
    with urllib.request.urlopen(req, timeout=180) as r:
        return r.read().decode("utf-8", "replace")


def parse(html: str) -> dict:
    """Pull {sequence: dG} out of the results table."""
    txt = re.sub(r"<[^>]*>", "|", html)
    toks = [t.strip() for t in txt.split("|")]
    toks = [t.replace("&nbsp;", "").strip() for t in toks]
    toks = [t for t in toks if t]
    out = {}
    for i, t in enumerate(toks):
        if re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]{10,}", t):
            for nxt in toks[i + 1:i + 4]:
                if re.fullmatch(r"-?\d+\.\d+", nxt):
                    out[t] = float(nxt)
                    break
    return out


def score_sequences(seqs, **kw) -> dict:
    cache = json.load(open(CACHE)) if CACHE.exists() else {}
    key = f"wl{int(kw.get('with_length', True))}_as{int(kw.get('allow_sub', False))}"
    cache.setdefault(key, {})
    todo = sorted({s for s in seqs if s not in cache[key]})
    print(f"[{key}] {len(seqs)} sequences, {len(todo)} not cached")
    for i in range(0, len(todo), BATCH):
        chunk = todo[i:i + BATCH]
        fasta = "\n".join(f">s{i+j}\n{s}" for j, s in enumerate(chunk))
        got = parse(post(fasta, **kw))
        miss = [s for s in chunk if s not in got]
        if miss:
            print(f"  WARNING: {len(miss)} sequences returned no value, e.g. {miss[:2]}")
        cache[key].update({s: v for s, v in got.items() if s in chunk})
        json.dump(cache, open(CACHE, "w"))
        print(f"  {min(i+BATCH, len(todo))}/{len(todo)} done")
        if i + BATCH < len(todo):
            time.sleep(DELAY)
    return cache[key]


def selftest():
    ref = {"AADLLFILVAILGGLFGAIVAFLLALKRG": -3.277,
           "AADVALLVAFVAYYTALIALIFAILATKRG": -2.103,
           "PLVLLLVLTLLVIFILYAIFGFTAWVVKRG": -5.006,
           "PLVFLFILFLVAGLAYLFTVLLLILLLVKRG": -5.867}
    got = parse(post("\n".join(f">T{i+1}\n{s}" for i, s in enumerate(ref))))
    ok = True
    for s, want in ref.items():
        have = got.get(s)
        flag = "OK " if have is not None and abs(have - want) < 1e-3 else "FAIL"
        ok &= flag == "OK "
        print(f"  {flag}  expected {want:+.3f}  got {have}")
    print("selftest PASSED" if ok else "selftest FAILED")
    return 0 if ok else 1


def build_variants(which):
    """Return {variant_label: mutated 31-aa model sequence}."""
    import pandas as pd
    cons = json.load(open(DATA / "construct.json"))
    seq, off = cons["model_sequence"], len(cons["n_flank"])
    out = {"WT": seq}

    hm = pd.read_csv(DATA / "exp_heatmap_single_subs.csv")
    for r in hm.itertuples():
        if r.alt_aa == "*":
            continue
        i = r.protein_pos - 1 + off
        assert seq[i] == r.ref_aa
        out[f"{r.ref_aa}{r.protein_pos}{r.alt_aa}"] = seq[:i] + r.alt_aa + seq[i + 1:]
    if which == "single_subs":
        return out

    # every other protein variant present in the filtered experimental set
    D = "/vast/projects/callab_procar_boyue/proCAR-DMS-modeling/raw-data/2026_04_Raw Data/"
    norm = pd.read_csv(D + "surface_barcode_scores_normalised_filtered.csv")
    # NB: 3-letter codes are 3 characters but "Stop" is 4, so the residue pattern
    # must be {2,3} trailing lowercase. Matching only {2} silently truncates
    # "Stop" to "Sto" and takes every nonsense-variant down with it.
    AA = r"[A-Z][a-z]{2,3}"
    for pv in sorted({p.split("|")[0].strip() for p in norm.ID}):
        m = re.fullmatch(rf"p\.\w+(\d+)_\w+\d+ins((?:{AA})+)", pv)
        if m:                                    # insertion between two positions
            res = re.findall(AA, m.group(2))
            if any(a not in AA3to1 or AA3to1[a] == "*" for a in res):
                continue                         # nonsense insertion: truncates, skip
            i = int(m.group(1)) + off
            out[pv] = seq[:i] + "".join(AA3to1[a] for a in res) + seq[i:]
            continue
        subs = re.findall(rf"({AA})(\d+)({AA})", pv)
        if subs and "del" not in pv:
            s = list(seq)
            bad = False
            for ref3, pos, alt3 in subs:
                i = int(pos) - 1 + off
                if (ref3 not in AA3to1 or alt3 not in AA3to1
                        or s[i] != AA3to1[ref3] or AA3to1[alt3] == "*"):
                    bad = True                   # nonsense or reference mismatch
                    break
                s[i] = AA3to1[alt3]
            if not bad:
                out[pv] = "".join(s)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["selftest", "score"])
    ap.add_argument("--set", default="single_subs", choices=["single_subs", "all"])
    ap.add_argument("--allow-sub", action="store_true")
    a = ap.parse_args()
    if a.mode == "selftest":
        return selftest()

    import pandas as pd
    variants = build_variants(a.set)
    print(f"built {len(variants)} variant sequences ({a.set})")
    scored = score_sequences(list(variants.values()),
                            with_length=True, allow_sub=a.allow_sub)
    rows = [{"variant": k, "sequence": v, "dg_app": scored.get(v)}
            for k, v in variants.items()]
    df = pd.DataFrame(rows)
    tag = "allowsub" if a.allow_sub else "full"
    p = HERE / f"dgpred_{a.set}_{tag}.csv"
    df.to_csv(p, index=False)
    print(f"wrote {p}: {df.dg_app.notna().sum()}/{len(df)} scored")
    if df.dg_app.notna().any():
        wt = df.loc[df.variant == "WT", "dg_app"]
        if len(wt):
            print(f"  WT dG_app = {wt.iloc[0]:+.3f} kcal/mol")
        print(f"  range {df.dg_app.min():+.3f} .. {df.dg_app.max():+.3f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
