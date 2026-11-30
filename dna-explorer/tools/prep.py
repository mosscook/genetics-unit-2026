"""Validate 1BNA coordinates and derive ideal B-DNA nucleotide templates.

Base frames follow Olson et al. (2001) J Mol Biol 313:229 "A standard reference
frame for the description of nucleic acid base-pair geometry" (3DNA convention).
"""
import json, math, sys
import numpy as np

SRC = sys.argv[1]
OUT = sys.argv[2]

# ---------- parse ----------
res = []
for line in open(SRC):
    line = line.strip()
    if not line or line.startswith('#'):
        continue
    if line.startswith('>'):
        _, ch, ri, rn = line.split()
        res.append(dict(chain=ch, resi=int(ri), resn=rn, atoms={}))
    else:
        n, x, y, z = line.split()
        res[-1]['atoms'][n] = np.array([float(x), float(y), float(z)])

print('residues', len(res), 'atoms', sum(len(r['atoms']) for r in res))

# ---------- topology ----------
BACKBONE = [("P","OP1"),("P","OP2"),("P","O5'"),("O5'","C5'"),("C5'","C4'"),("C4'","O4'"),
            ("C4'","C3'"),("C3'","O3'"),("C3'","C2'"),("C2'","C1'"),("C1'","O4'")]
PUR = [("N9","C8"),("C8","N7"),("N7","C5"),("C5","C6"),("C6","N1"),("N1","C2"),("C2","N3"),
       ("N3","C4"),("C4","C5"),("C4","N9")]
BASE = {
 'A': [("C1'","N9")] + PUR + [("C6","N6")],
 'G': [("C1'","N9")] + PUR + [("C6","O6"),("C2","N2")],
 'C': [("C1'","N1"),("N1","C2"),("C2","O2"),("C2","N3"),("N3","C4"),("C4","N4"),("C4","C5"),("C5","C6"),("C6","N1")],
 'T': [("C1'","N1"),("N1","C2"),("C2","O2"),("C2","N3"),("N3","C4"),("C4","O4"),("C4","C5"),("C5","C7"),("C5","C6"),("C6","N1")],
}
bad = []
for i, r in enumerate(res):
    b = r['resn'][1]
    for a1, a2 in BACKBONE + BASE[b]:
        if a1 in r['atoms'] and a2 in r['atoms']:
            d = np.linalg.norm(r['atoms'][a1] - r['atoms'][a2])
            if not 1.15 < d < 1.70:
                bad.append((r['chain'], r['resi'], a1, a2, round(d, 3)))
    if i + 1 < len(res) and res[i+1]['chain'] == r['chain']:
        d = np.linalg.norm(r['atoms']["O3'"] - res[i+1]['atoms']['P'])
        if not 1.45 < d < 1.75:
            bad.append((r['chain'], r['resi'], "O3'", 'P+1', round(d, 3)))
print('bond outliers:', bad if bad else 'none')

# ---------- standard bases (Olson 2001 / 3DNA Atomic_*.pdb) ----------
STD = {
 'A': {"C1'":(-2.479,5.346,0),"N9":(-1.291,4.498,0),"C8":(0.024,4.897,0),"N7":(0.877,3.902,0),
       "C5":(0.071,2.771,0),"C6":(0.369,1.398,0),"N6":(1.611,0.909,0),"N1":(-0.668,0.532,0),
       "C2":(-1.912,1.023,0),"N3":(-2.320,2.290,0),"C4":(-1.267,3.124,0)},
 'G': {"C1'":(-2.477,5.399,0),"N9":(-1.289,4.551,0),"C8":(0.023,4.962,0),"N7":(0.870,3.969,0),
       "C5":(0.071,2.833,0),"C6":(0.424,1.460,0),"O6":(1.554,0.955,0),"N1":(-0.700,0.641,0),
       "C2":(-1.999,1.087,0),"N2":(-2.949,0.139,-0.001),"N3":(-2.342,2.364,0.001),"C4":(-1.265,3.177,0)},
 'C': {"C1'":(-2.477,5.402,0),"N1":(-1.285,4.542,0),"C2":(-1.472,3.158,0),"O2":(-2.628,2.709,0.001),
       "N3":(-0.391,2.344,0),"C4":(0.837,2.868,0),"N4":(1.875,2.027,0.001),"C5":(1.056,4.275,0),
       "C6":(-0.023,5.068,0)},
 'T': {"C1'":(-2.481,5.354,0),"N1":(-1.284,4.500,0),"C2":(-1.462,3.135,0),"O2":(-2.562,2.608,0),
       "N3":(-0.298,2.407,0),"C4":(0.994,2.897,0),"O4":(1.944,2.119,0),"C5":(1.106,4.338,0),
       "C7":(2.466,4.961,0.001),"C6":(-0.024,5.057,0)},
}

def kabsch(P, Q):
    """R, t minimizing |R P + t - Q|"""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, d])
    R = Vt.T @ D @ U.T
    return R, qc - R @ pc

def base_frame(r):
    b = r['resn'][1]
    names = [n for n in STD[b] if n != "C1'"]  # ring + exocyclic, as 3DNA
    P = np.array([STD[b][n] for n in names])
    Q = np.array([r['atoms'][n] for n in names])
    R, t = kabsch(P, Q)
    rms = math.sqrt(((P @ R.T + t - Q) ** 2).sum(1).mean())
    return R, t, rms  # columns of R = x,y,z axes in world; t = origin

A = [r for r in res if r['chain'] == 'A']
B = [r for r in res if r['chain'] == 'B']
pairs = [(A[i], B[11 - i]) for i in range(12)]
frames = []
rmss = []
for r1, r2 in pairs:
    R1, t1, e1 = base_frame(r1)
    R2, t2, e2 = base_frame(r2)
    rmss += [e1, e2]
    R2f = R2 @ np.diag([1, -1, -1])  # flip complementary base: y,z reversed
    # mid frame (simple average + orthonormalize; fine for small buckle/propeller)
    M = R1 + R2f
    U, S, Vt = np.linalg.svd(M)
    Rm = U @ Vt
    om = (t1 + t2) / 2
    frames.append((Rm, om))
print('std-base fit rms: mean %.3f max %.3f' % (np.mean(rmss), np.max(rmss)))

# step parameters (rise along mid z, twist about mid z) — simple estimate
tw, ri = [], []
for k in range(11):
    (R1, o1), (R2, o2) = frames[k], frames[k + 1]
    Rrel = R1.T @ R2
    twist = math.degrees(math.atan2(Rrel[1, 0] - Rrel[0, 1], Rrel[0, 0] + Rrel[1, 1]))
    zmid = (R1[:, 2] + R2[:, 2]); zmid /= np.linalg.norm(zmid)
    tw.append(twist); ri.append(float((o2 - o1) @ zmid))
print('twist', [round(x, 1) for x in tw], 'mean %.2f' % np.mean(tw))
print('rise ', [round(x, 2) for x in ri], 'mean %.2f' % np.mean(ri))

# ---------- crystal: align helix axis to +X, centre ----------
origins = np.array([o for _, o in frames])
zs = np.array([R[:, 2] for R, _ in frames])
axis = zs.mean(0); axis /= np.linalg.norm(axis)
centre = origins.mean(0)
# build rotation taking axis -> +X
def rot_to(a, b):
    v = np.cross(a, b); c = a @ b
    vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + vx + vx @ vx / (1 + c)
Rw = rot_to(axis, np.array([1.0, 0, 0]))
crystal = []
for r in res:
    crystal.append(dict(c=r['chain'], i=r['resi'], n=r['resn'][1],
                        a=[[n] + [round(float(v), 3) for v in (Rw @ (p - centre))] for n, p in r['atoms'].items()]))
print('crystal axis residual: origins spread perpendicular to axis (A):',
      np.round(np.linalg.norm((origins - centre) - np.outer((origins - centre) @ axis, axis), axis=1), 2))

# ---------- consensus backbone in bp frame (strand-I sense) ----------
BB = ["P", "OP1", "OP2", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "C1'"]
acc = {n: [] for n in BB}
for k, (r1, r2) in enumerate(pairs):
    R, o = frames[k]
    for r, flip in ((r1, False), (r2, True)):
        for n in BB:
            if n not in r['atoms']:
                continue
            p = R.T @ (r['atoms'][n] - o)
            if flip:
                p = p * np.array([1, -1, -1])
            # only use interior steps for the phosphate (ends are frayed)
            if n in ("P", "OP1", "OP2", "O5'") and (k in (0, 11)):
                continue
            acc[n].append(p)
bb = {n: np.mean(acc[n], 0) for n in BB}
print('backbone samples', {n: len(v) for n, v in acc.items()})

# ---------- choose helix so that O3'(k)->P(k+1) closes ----------
def screw(p, k, twist, rise):
    a = math.radians(twist * k)
    c, s = math.cos(a), math.sin(a)
    return np.array([c * p[0] - s * p[1], s * p[0] + c * p[1], p[2] + rise * k])

TW, RI = 36.0, 3.38
d = np.linalg.norm(screw(bb['P'], 1, TW, RI) - bb["O3'"])
print("ideal 36/3.38 O3'-P(next) = %.3f" % d)
# nudge phosphate group (P, OP1, OP2) rigidly so the O3'-P bond is 1.60 A, keep P-O5' bond
Pn = screw(bb['P'], 1, TW, RI)
O3 = bb["O3'"]
O5n = screw(bb["O5'"], 1, TW, RI)
# target P on segment such that |P-O3'|~1.60 and |P-O5'|~1.59: solve by small optimisation
best = None
for _ in range(1):
    P = Pn.copy()
    for it in range(400):
        g = np.zeros(3)
        for q, L in ((O3, 1.60), (O5n, 1.59)):
            v = P - q; dl = np.linalg.norm(v)
            g += (dl - L) * v / dl
        g += 0.05 * (P - Pn)
        P -= 0.3 * g
    best = P
shift_next = best - Pn
# express the shift back in the frame of residue k+1 (inverse screw rotation)
a = -math.radians(TW)
c, s = math.cos(a), math.sin(a)
shift_local = np.array([c * shift_next[0] - s * shift_next[1], s * shift_next[0] + c * shift_next[1], shift_next[2]])
for n in ("P", "OP1", "OP2"):
    bb[n] = bb[n] + shift_local
print('phosphate nudge (A): %.3f' % np.linalg.norm(shift_local))
print("after: O3'-P(next) %.3f, P-O5' %.3f" % (
    np.linalg.norm(screw(bb['P'], 1, TW, RI) - bb["O3'"]), np.linalg.norm(bb['P'] - bb["O5'"])))

# ---------- assemble per-base templates (strand-I nucleotide in bp frame) ----------
templates = {}
for b in 'ATGC':
    atoms = [[n] + [round(float(v), 3) for v in bb[n]] for n in BB if n != "C1'"]
    atoms.append(["C1'"] + [round(float(v), 3) for v in bb["C1'"]])
    for n, p in STD[b].items():
        if n == "C1'":
            continue
        atoms.append([n] + [round(float(v), 3) for v in p])
    templates[b] = atoms
# uracil (RNA): thymine without the C7 methyl
templates['U'] = [x for x in templates['T'] if x[0] != 'C7']
# 2'-OH for ribose: tetrahedral position on C2', same face as O3'
C1, C2, C3, O3p = bb["C1'"], bb["C2'"], bb["C3'"], bb["O3'"]
b1 = (C1 - C2) / np.linalg.norm(C1 - C2); b2 = (C3 - C2) / np.linalg.norm(C3 - C2)
w = -(b1 + b2); w /= np.linalg.norm(w)
nrm = np.cross(b1, b2); nrm /= np.linalg.norm(nrm)
cands = [w * 0.577 + nrm * 0.816, w * 0.577 - nrm * 0.816]
o2 = max(cands, key=lambda v: v @ (O3p - C3))
o2 = C2 + 1.41 * o2 / np.linalg.norm(o2)
templates['O2p'] = [round(float(v), 3) for v in o2]

# checks for glycosidic bond lengths
for b, nN in (('A', 'N9'), ('G', 'N9'), ('C', 'N1'), ('T', 'N1')):
    print(b, "C1'-%s %.3f" % (nN, np.linalg.norm(bb["C1'"] - np.array(STD[b][nN]))),
          "C1'-O4' %.3f C1'-C2' %.3f" % (np.linalg.norm(bb["C1'"] - bb["O4'"]), np.linalg.norm(bb["C1'"] - bb["C2'"])))

# pairing distances in the ideal pair (H-bond check)
def flipped(p): return np.array([p[0], -p[1], -p[2]])
for b1n, b2n, hb in (('A', 'T', [("N6", "O4"), ("N1", "N3")]),
                     ('G', 'C', [("O6", "N4"), ("N1", "N3"), ("N2", "O2")])):
    for x, y in hb:
        print(b1n + b2n, x, y, '%.2f' % np.linalg.norm(np.array(STD[b1n][x]) - flipped(STD[b2n][y])))

cframes = []
for R, o in frames:
    oo = Rw @ (o - centre); RR = Rw @ R
    cframes.append([round(float(v), 3) for v in list(oo) + list(RR[:, 0]) + list(RR[:, 1]) + list(RR[:, 2])])

json.dump(dict(source='PDB 1BNA', twist=TW, rise=RI, templates=templates, crystal=crystal, crystalFrames=cframes,
               crystalTwist=round(float(np.mean(tw)), 2), crystalRise=round(float(np.mean(ri)), 2)),
          open(OUT, 'w'), separators=(',', ':'))
print('wrote', OUT)
