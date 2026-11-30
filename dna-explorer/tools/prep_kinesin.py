"""Kinesin scene data for the DNA Explorer (Phase 4).

Reads 4HNA (KIF5B motor on alpha/beta tubulin) and 3ZFW (light-chain TPR + cargo peptide)
biological-assembly files and writes compact JSON:
  - one Ca bead per resolved amino acid, int16 at 0.1 A, in a frame built from the structure itself
  - coarse "Goodsell" beads per tubulin monomer (k-means of Ca) for the microtubule lattice
Usage: python3 -I prep_kinesin.py <pdb_dir> <out.json>
"""
import sys, json, base64
import numpy as np

SRC, OUT = sys.argv[1], sys.argv[2]
AA1 = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
       'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P', 'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V', 'MSE': 'M'}

def ca(path, chain):
    out, seen = [], set()
    for l in open(path):
        if l.startswith('ENDMDL'): break
        if not l.startswith('ATOM') or l[12:16] != ' CA ' or l[21] != chain: continue
        key = (l[22:27])
        if key in seen: continue          # first altloc only
        seen.add(key)
        out.append((int(l[22:26]), AA1.get(l[17:20], 'X'), [float(l[30:38]), float(l[38:46]), float(l[46:54])]))
    return out

def pack(xyz):
    q = np.round(np.asarray(xyz) * 10).astype('<i2')
    assert np.abs(np.asarray(xyz) * 10).max() < 32000
    return base64.b64encode(q.tobytes()).decode()

def kmeans(X, k, iters=60, seed=1):
    rng = np.random.default_rng(seed)
    C = X[rng.choice(len(X), k, replace=False)]
    for _ in range(iters):
        lab = np.argmin(((X[:, None] - C[None]) ** 2).sum(-1), 1)
        C = np.array([X[lab == i].mean(0) if np.any(lab == i) else C[i] for i in range(k)])
    lab = np.argmin(((X[:, None] - C[None]) ** 2).sum(-1), 1)
    R = np.array([np.sqrt(((X[lab == i] - C[i]) ** 2).sum(-1).mean()) + 3.2 for i in range(k)])
    return C, R

p4 = f'{SRC}/4HNA.pdb1'
A, B, K = ca(p4, 'A'), ca(p4, 'B'), ca(p4, 'K')
xa, xb, xk = (np.array([r[2] for r in c]) for c in (A, B, K))
cA, cB, cK = xa.mean(0), xb.mean(0), xk.mean(0)
O = np.vstack([xa, xb]).mean(0)
ax = cB - cA; ax /= np.linalg.norm(ax)          # alpha -> beta: toward the microtubule plus end
rad = cK - O; rad -= ax * (rad @ ax); rad /= np.linalg.norm(rad)   # outward: where kinesin sits
lat = np.cross(ax, rad)
R = np.vstack([ax, rad, lat])                   # rows: frame axes
to = lambda X: (np.asarray(X) - O) @ R.T
fa, fb, fk = to(xa), to(xb), to(xk)
print('alpha-beta centroid distance %.1f A; head centroid height above dimer axis %.1f A' % (np.linalg.norm(cB - cA), (to(cK[None])[0][1])))
print('dimer extent along axis %.1f..%.1f, radial %.1f..%.1f' % (np.vstack([fa, fb])[:, 0].min(), np.vstack([fa, fb])[:, 0].max(), np.vstack([fa, fb])[:, 1].min(), np.vstack([fa, fb])[:, 1].max()))

def coarse(F, k):
    C, Rr = kmeans(F, k)
    return {'c': pack(C), 'r': [round(float(x), 1) for x in Rr]}

p3 = f'{SRC}/3ZFW.pdb1'
T, X = ca(p3, 'A'), ca(p3, 'X')
xt, xx = np.array([r[2] for r in T]), np.array([r[2] for r in X])
ct = xt.mean(0)
u, s, vt = np.linalg.svd(xt - ct)
cargo = xx.mean(0) - ct; cargo /= np.linalg.norm(cargo)   # TPR face that grips cargo
long = vt[0] - cargo * (vt[0] @ cargo); long /= np.linalg.norm(long)
RT = np.vstack([long, cargo, np.cross(long, cargo)])
tt = lambda Y: (np.asarray(Y) - ct) @ RT.T
print('TPR: %d Ca, extent %.1f A; peptide %d Ca' % (len(T), np.ptp(tt(xt)[:, 0]), len(X)))

seq = lambda c: ''.join(r[1] for r in c)
num = lambda c: [c[0][0], c[-1][0]]
out = {
    'scale': 10,
    'head': {'xyz': pack(fk), 'seq': seq(K), 'res': num(K), 'n': len(K)},
    'alpha': {'xyz': pack(fa), 'seq': seq(A), 'res': num(A), 'n': len(A), 'full': coarse(fa, 16), 'lite': coarse(fa, 6)},
    'beta': {'xyz': pack(fb), 'seq': seq(B), 'res': num(B), 'n': len(B), 'full': coarse(fb, 16), 'lite': coarse(fb, 6)},
    'tpr': {'xyz': pack(tt(xt)), 'seq': seq(T), 'res': num(T), 'n': len(T)},
    'pep': {'xyz': pack(tt(xx)), 'seq': seq(X), 'n': len(X)},
}
json.dump(out, open(OUT, 'w'), separators=(',', ':'))
print('wrote', OUT, len(open(OUT).read()), 'bytes')
print('head seq start', seq(K)[:40], '... neck end', seq(K)[-15:])
