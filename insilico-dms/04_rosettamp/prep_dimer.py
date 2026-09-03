#!/usr/bin/env python3
"""
Prepare the real proMP C2.1 dimer (PDB 6W9Z) for RosettaMP.

This replaces the ideal PyMOL helix built earlier. 6W9Z is the crystal structure of
the very construct this DMS was performed on:

    6W9Z  EPE LTVALILGIFLGTFIAFWVVYLL RRLC     2.7 A, 6 chains = 3 dimers
    DMS    W  LTVALILGIFLGTFIAFWVVYLL  W
              \-------- identical --------/

So the designed segment is shared exactly, and W1/W25 in the DMS numbering are the
interfacial tryptophan anchors that replace the crystal peptide's EPE/RRLC handles.
Positions L2/T3 and L23/L24 - the two compound-substitution blocks - map onto crystal
residues that are present and ordered, so they can be modelled directly.

Steps: take one dimer, orient the bundle axis onto z with the DMS N-terminus at +z
(extracellular), write a span file covering both chains.
"""
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
CHAINS = ("A", "B")

atoms = [l.rstrip("\n") for l in open(HERE / "6w9z.pdb")
         if l.startswith("ATOM") and l[21] in CHAINS and l[16] in (" ", "A")]


def xyz(l):
    return np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])


def resi(l):
    return int(l[22:26])


def nm(l):
    return l[12:16].strip()


AA3to1 = dict(ALA="A", ARG="R", ASN="N", ASP="D", CYS="C", GLN="Q", GLU="E", GLY="G",
              HIS="H", ILE="I", LEU="L", LYS="K", MET="M", PHE="F", PRO="P", SER="S",
              THR="T", TRP="W", TYR="Y", VAL="V")

seq = {}
for l in atoms:
    if nm(l) == "CA":
        seq[(l[21], resi(l))] = AA3to1.get(l[17:20], "X")
for c in CHAINS:
    r = sorted(k[1] for k in seq if k[0] == c)
    print(f"  chain {c}: residues {r[0]}-{r[-1]}  "
          f"{''.join(seq[(c,i)] for i in r)}")

# DMS position p <-> crystal residue p+70. Chain A is P70..L97 =
# PELTVALILGIFLGTFIAFWVVYLLRRL, so DMS L2 = L72, T3 = T73, L23 = L93, L24 = L94.
DMS_TO_XTAL = lambda p: p + 70   # crystal numbering starts at 70 (P70 = EPE-P)
for p, expect in ((2, "L"), (3, "T"), (23, "L"), (24, "L")):
    got = seq.get(("A", DMS_TO_XTAL(p)))
    flag = "OK " if got == expect else "MISMATCH"
    print(f"  DMS {p:2d} -> crystal {DMS_TO_XTAL(p):2d}: expect {expect}, got {got}  [{flag}]")
    if got != expect:
        sys.exit("numbering map is wrong; stop before doing anything with it")

# ---- orient: bundle axis of the designed segment onto z, DMS N-term to +z ----
core = [l for l in atoms if nm(l) == "CA" and 72 <= resi(l) <= 94]
P = np.array([xyz(l) for l in core])
cen = P.mean(axis=0)
axis = np.linalg.svd(P - cen)[2][0]
first = np.array([xyz(l) for l in core if resi(l) <= 74]).mean(axis=0)
last = np.array([xyz(l) for l in core if resi(l) >= 92]).mean(axis=0)
if np.dot(last - first, axis) > 0:
    axis = -axis            # point the axis from C-term toward N-term
axis /= np.linalg.norm(axis)

z = np.array([0.0, 0.0, 1.0])
c = float(np.dot(axis, z))
k = np.cross(axis, z)
K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
R = np.eye(3) + K + K @ K / (1 + c) if abs(c + 1) > 1e-8 else np.diag([1, -1, -1.0])

out = []
for l in atoms:
    p = (xyz(l) - cen) @ R.T
    out.append(f"{l[:30]}{p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}{l[54:]}")
(HERE / "promp_c21_dimer_mem.pdb").write_text("\n".join(out) + "\nTER\nEND\n")

zs = {c_: [( resi(l), ((xyz(l) - cen) @ R.T)[2]) for l in atoms
           if nm(l) == "CA" and l[21] == c_] for c_ in CHAINS}
za = dict(zs["A"])
print(f"\n  oriented: chain A core CA z from {za[72]:+.1f} to {za[94]:+.1f} A")
print(f"    DMS N-term side (crystal 72)  z = {za[72]:+.1f}   -> extracellular, should be POSITIVE")
print(f"    DMS C-term side (crystal 94) z = {za[94]:+.1f}   -> cytoplasmic,   should be NEGATIVE")

inside = sorted(r for r, zz in za.items() if abs(zz) <= 15.0)
print(f"    residues within +/-15 A of the midplane: {inside[0]}-{inside[-1]} ({len(inside)} residues)")

with open(HERE / "promp_c21_dimer.span", "w") as f:
    f.write("Rosetta-generated spanfile from proMP C2.1 crystal dimer\n")
    f.write(f"{len(CHAINS)} {sum(len(v) for v in zs.values())}\nantiparallel\nn2c\n")
    for c_ in CHAINS:
        f.write(f"\t{inside[0]}\t{inside[-1]}\n")
print(f"\n  wrote promp_c21_dimer_mem.pdb and promp_c21_dimer.span")
