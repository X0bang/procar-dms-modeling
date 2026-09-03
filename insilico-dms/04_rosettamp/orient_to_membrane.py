#!/usr/bin/env python3
"""
Orient an ideal TM helix into RosettaMP membrane coordinates:
  membrane normal = z, membrane centre = origin.

The helix principal axis (SVD on core CA atoms) is rotated onto +z and the core
centroid is moved to the origin. "Core" = the 25-aa proCAR2 TM segment, i.e. the
modelling unit minus the 3 flanking residues at each end.

N-terminus is forced to point to +z (extracellular) so that the resulting
topology matches the construct: N-term extracellular, C-term cytoplasmic.
"""
import sys
import numpy as np

PDB_IN, PDB_OUT = sys.argv[1], sys.argv[2]
CORE_FIRST, CORE_LAST = int(sys.argv[3]), int(sys.argv[4])   # 1-based resseq of the TM span

atoms = []
for line in open(PDB_IN):
    if line.startswith(("ATOM", "HETATM")):
        atoms.append(line.rstrip("\n"))

def xyz(l):   return np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
def resi(l):  return int(l[22:26])
def name(l):  return l[12:16].strip()

coords = np.array([xyz(l) for l in atoms])
ca = np.array([xyz(l) for l in atoms if name(l) == "CA" and CORE_FIRST <= resi(l) <= CORE_LAST])
ca_resi = np.array([resi(l) for l in atoms if name(l) == "CA" and CORE_FIRST <= resi(l) <= CORE_LAST])
assert len(ca) >= 10, f"only {len(ca)} core CA atoms found"

centroid = ca.mean(axis=0)
u, s, vt = np.linalg.svd(ca - centroid)
axis = vt[0] / np.linalg.norm(vt[0])

# orient N->C along the axis, then flip so that the N-terminus sits at +z
if np.dot(ca[-1] - ca[0], axis) < 0:
    axis = -axis
axis = -axis          # N-term to +z  (extracellular)

def rotation_onto_z(v):
    z = np.array([0.0, 0.0, 1.0])
    v = v / np.linalg.norm(v)
    c = np.dot(v, z)
    if np.isclose(c, 1.0):  return np.eye(3)
    if np.isclose(c, -1.0): return np.diag([1.0, -1.0, -1.0])
    k = np.cross(v, z)
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + K + K @ K * (1.0 / (1.0 + c))

R = rotation_onto_z(axis)
new = (coords - centroid) @ R.T

out = []
for l, p in zip(atoms, new):
    out.append(f"{l[:30]}{p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}{l[54:]}")
with open(PDB_OUT, "w") as f:
    f.write("\n".join(out) + "\nTER\nEND\n")

ca_new = np.array([xyz(l) for l in out if name(l) == "CA" and CORE_FIRST <= resi(l) <= CORE_LAST])
print(f"wrote {PDB_OUT}: {len(out)} atoms")
print(f"  core CA z-range : {ca_new[:,2].min():7.2f} .. {ca_new[:,2].max():7.2f} Angstrom "
      f"(span {np.ptp(ca_new[:,2]):.1f} A; a 25-aa helix should be ~37 A)")
print(f"  N-term core CA z: {ca_new[0,2]:7.2f} (resi {ca_resi[0]})   "
      f"C-term core CA z: {ca_new[-1,2]:7.2f} (resi {ca_resi[-1]})")
print(f"  lateral spread  : x {np.ptp(ca_new[:,0]):.1f}  y {np.ptp(ca_new[:,1]):.1f} A (should be small)")
