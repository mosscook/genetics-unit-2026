"""Turn the combined PDB download into compact per-structure JSON files for the DNA Explorer.

Input lines (made in the browser from RCSB assembly files):
  #ENTRY <id> <src>        start of a structure
  #TITLE... / #COMPND...   header lines
  <model> <PDB columns 13-54> <element>
Output: <outdir>/<id>.json with Int16 coordinates (0.1 Å), names, residues, secondary
structure (simplified DSSP), element counts and a canonical placement frame.
"""
import sys, json, math, base64
import numpy as np
from scipy.spatial import cKDTree

SRC, OUTDIR = sys.argv[1], sys.argv[2]
MODES = {
    '1ERI': 'dna-com', '1T7P': 'dna-primer', '1X9N': 'dna-com', '1A36': 'dna-com', '1I6H': 'rnap',
    '1KX5': 'nucleosome', '1AXC': 'ring', '2GXA': 'ring', '1DDE': 'free', '4HHB': 'free',
    '1EYG': 'dna-com', '1YTB': 'dna-com', '4OO8': 'dna-com', '5F9R': 'dna-com', '1TEZ': 'dna-com', '1E3M': 'dna-com',
    # test entries
    'TRING': 'ring', 'TFREE': 'free', 'TDNA': 'dna-com', 'TNUC': 'nucleosome',
}
AA1 = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
       'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P', 'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V',
       'MSE': 'M', 'SEC': 'U'}
NUC1 = {'DA': 'A', 'DC': 'C', 'DG': 'G', 'DT': 'T', 'DU': 'U', 'A': 'A', 'C': 'C', 'G': 'G', 'U': 'U'}
RNA = {'A', 'C', 'G', 'U'}

def parse(path):
    entries, cur = {}, None
    for line in open(path):
        line = line.rstrip('\n')
        if line.startswith('#ENTRY'):
            _, pid, src = line.split()[:3]
            cur = entries[pid] = dict(id=pid, src=src, title=[], compnd=[], atoms=[])
            continue
        if line.startswith('#TITLE'):
            cur['title'].append(line[11:].strip()); continue
        if line.startswith('#COMPND'):
            cur['compnd'].append(line[11:].strip()); continue
        if not line.strip() or line.startswith('#'):
            continue
        model, rest = line.split(' ', 1)
        s = rest[:42]
        el = rest[43:].strip().upper() or s[0:4].strip()[0]
        cur['atoms'].append(dict(model=int(model), name=s[0:4].strip(), resn=s[5:8].strip(), ch=s[9],
                                 resi=int(s[10:14]), ic=s[14].strip(),
                                 p=(float(s[18:26]), float(s[26:34]), float(s[34:42])), el=el))
    return entries

def build(e):
    """Group atoms into chains and residues; keep protein and nucleic-acid residues only."""
    chains, order = {}, []
    for a in e['atoms']:
        key = (a['model'], a['ch'])
        if key not in chains:
            chains[key] = []; order.append(key)
        ch = chains[key]
        rk = (a['resi'], a['ic'], a['resn'])
        if not ch or ch[-1]['key'] != rk:
            ch.append(dict(key=rk, resn=a['resn'], resi=a['resi'], atoms=[]))
        ch[-1]['atoms'].append(a)
    out = []
    multi = len({k[0] for k in order}) > 1
    for key in order:
        res = chains[key]
        np_ = sum(1 for r in res if r['resn'] in AA1)
        nn = sum(1 for r in res if r['resn'] in NUC1)
        if np_ >= nn and np_ > 0:
            kind = 'p'; res = [r for r in res if r['resn'] in AA1]
        elif nn > 0:
            kind = 'r' if all(r['resn'] in RNA for r in res if r['resn'] in NUC1) else 'd'
            res = [r for r in res if r['resn'] in NUC1]
        else:
            continue
        cid = key[1] + ("'" * (key[0] - 1) if multi else '')
        out.append(dict(id=cid, kind=kind, res=res))
    return out

def dssp_lite(res):
    """Simplified DSSP: alpha helices from i->i+4 H-bond turns, strands from beta bridges."""
    n = len(res)
    ss = ['C'] * n
    def g(r, nm):
        for a in r['atoms']:
            if a['name'] == nm: return np.array(a['p'])
        return None
    N = [g(r, 'N') for r in res]; C = [g(r, 'C') for r in res]; O = [g(r, 'O') for r in res]; CA = [g(r, 'CA') for r in res]
    ok = [all(v is not None for v in (N[i], C[i], O[i], CA[i])) for i in range(n)]
    H = [None] * n
    for i in range(1, n):
        if ok[i] and ok[i - 1] and np.linalg.norm(C[i - 1] - N[i]) < 2.0:
            v = C[i - 1] - O[i - 1]; H[i] = N[i] + v / np.linalg.norm(v)
    idx = [i for i in range(n) if ok[i]]
    if len(idx) < 5: return ''.join(ss)
    tree = cKDTree(np.array([CA[i] for i in idx]))
    hb = set()  # (i, j): O of i accepts H-N of j
    for a, b in tree.query_pairs(9.0):
        for i, j in ((idx[a], idx[b]), (idx[b], idx[a])):
            if H[j] is None or abs(i - j) < 2: continue
            rON = np.linalg.norm(O[i] - N[j]); rCH = np.linalg.norm(C[i] - H[j]); rOH = np.linalg.norm(O[i] - H[j]); rCN = np.linalg.norm(C[i] - N[j])
            E = 0.084 * 332 * (1 / rON + 1 / rCH - 1 / rOH - 1 / rCN)
            if E < -0.5: hb.add((i, j))
    turn4 = [(i, i + 4) in hb for i in range(n)]
    for i in range(1, n - 4):
        if turn4[i - 1] and turn4[i]:
            for k in range(i, i + 4): ss[k] = 'H'
    bridge = [False] * n
    pairs = [(idx[a], idx[b]) for a, b in tree.query_pairs(6.0)]
    for i, j in pairs:
        if abs(i - j) < 3 or i < 1 or j < 1 or i >= n - 1 or j >= n - 1: continue
        par = ((i - 1, j) in hb and (j, i + 1) in hb) or ((j - 1, i) in hb and (i, j + 1) in hb)
        anti = ((i, j) in hb and (j, i) in hb) or ((i - 1, j + 1) in hb and (j - 1, i + 1) in hb)
        if par or anti: bridge[i] = bridge[j] = True
    for i in range(n):
        if bridge[i] and ss[i] != 'H': ss[i] = 'E'
    # fill single gaps inside strands, drop isolated bridges
    for i in range(1, n - 1):
        if ss[i] == 'C' and ss[i - 1] == 'E' and ss[i + 1] == 'E': ss[i] = 'E'
    for i in range(n):
        if ss[i] == 'E' and (i == 0 or ss[i - 1] != 'E') and (i == n - 1 or ss[i + 1] != 'E'): ss[i] = 'C'
    return ''.join(ss)

def pca(P):
    c = P.mean(0); U, S, Vt = np.linalg.svd(P - c, full_matrices=False); return c, Vt

def coords(chains, kinds=None, names=None):
    pts = []
    for ch in chains:
        if kinds and ch['kind'] not in kinds: continue
        for r in ch['res']:
            for a in r['atoms']:
                if names and a['name'] not in names: continue
                pts.append(a['p'])
    return np.array(pts) if pts else np.zeros((0, 3))

def unit(v): return v / np.linalg.norm(v)

def frame_from(axis, up, anchor):
    x = unit(axis); y = up - (up @ x) * x
    y = unit(y) if np.linalg.norm(y) > 1e-6 else unit(np.cross(x, [0, 0, 1] if abs(x[2]) < .9 else [0, 1, 0]))
    z = np.cross(x, y)
    return np.array([x, y, z]), anchor

# standard base geometry (Olson et al. 2001) for base-pair frames
STD = {
 'A': {"N9": (-1.291, 4.498, 0), "C8": (0.024, 4.897, 0), "N7": (0.877, 3.902, 0), "C5": (0.071, 2.771, 0), "C6": (0.369, 1.398, 0), "N6": (1.611, 0.909, 0), "N1": (-0.668, 0.532, 0), "C2": (-1.912, 1.023, 0), "N3": (-2.320, 2.290, 0), "C4": (-1.267, 3.124, 0)},
 'G': {"N9": (-1.289, 4.551, 0), "C8": (0.023, 4.962, 0), "N7": (0.870, 3.969, 0), "C5": (0.071, 2.833, 0), "C6": (0.424, 1.460, 0), "O6": (1.554, 0.955, 0), "N1": (-0.700, 0.641, 0), "C2": (-1.999, 1.087, 0), "N2": (-2.949, 0.139, -0.001), "N3": (-2.342, 2.364, 0.001), "C4": (-1.265, 3.177, 0)},
 'C': {"N1": (-1.285, 4.542, 0), "C2": (-1.472, 3.158, 0), "O2": (-2.628, 2.709, 0.001), "N3": (-0.391, 2.344, 0), "C4": (0.837, 2.868, 0), "N4": (1.875, 2.027, 0.001), "C5": (1.056, 4.275, 0), "C6": (-0.023, 5.068, 0)},
 'T': {"N1": (-1.284, 4.500, 0), "C2": (-1.462, 3.135, 0), "O2": (-2.562, 2.608, 0), "N3": (-0.298, 2.407, 0), "C4": (0.994, 2.897, 0), "O4": (1.944, 2.119, 0), "C5": (1.106, 4.338, 0), "C6": (-0.024, 5.057, 0)},
}
def base_frame(r):
    b = NUC1[r['resn']]; b = 'T' if b == 'U' else b
    at = {a['name']: np.array(a['p']) for a in r['atoms']}
    names = [n for n in STD[b] if n in at]
    if len(names) < 6: return None
    P = np.array([STD[b][n] for n in names]); Q = np.array([at[n] for n in names])
    pc, qc = P.mean(0), Q.mean(0); Hm = (P - pc).T @ (Q - qc); U, S, Vt = np.linalg.svd(Hm)
    D = np.diag([1, 1, np.sign(np.linalg.det(Vt.T @ U.T))]); R = Vt.T @ D @ U.T
    return R, qc - R @ pc

def bp_frames(c1, c2):
    a = c1['res']; b = list(reversed(c2['res'])); n = min(len(a), len(b)); out = []
    for i in range(n):
        f1, f2 = base_frame(a[i]), base_frame(b[i])
        if not f1 or not f2: out.append(None); continue
        R2f = f2[0] @ np.diag([1, -1, -1]); U, S, Vt = np.linalg.svd(f1[0] + R2f)
        out.append((U @ Vt, (f1[1] + f2[1]) / 2))
    return out

def process(e):
    pid = e['id']; mode = MODES.get(pid, 'free')
    chains = build(e)
    prot = coords(chains, {'p'}); dna = coords(chains, {'d'}); nuc = coords(chains, {'d', 'r'})
    meta = dict(mode=mode)
    if mode in ('dna-com', 'dna-primer') and len(dna) > 30:
        c, V = pca(dna); axis = V[0]
        dchains = [ch for ch in chains if ch['kind'] == 'd']
        if mode == 'dna-primer':
            primer = min(dchains, key=lambda ch: len(ch['res']))
            c1 = [np.array(a['p']) for r in primer['res'] for a in r['atoms'] if a['name'] == "C1'"]
            if (c1[-1] - c1[0]) @ axis < 0: axis = -axis
            anchor = c + ((c1[-1] - c) @ axis) * axis
            meta['primer'] = primer['id']
        else:
            first = dchains[0]
            c1 = [np.array(a['p']) for r in first['res'] for a in r['atoms'] if a['name'] == "C1'"]
            if len(c1) > 1 and (c1[-1] - c1[0]) @ axis < 0: axis = -axis
            pc = prot.mean(0) if len(prot) else c
            anchor = c + ((pc - c) @ axis) * axis
        up = (prot.mean(0) if len(prot) else c + V[1]) - anchor
        R, o = frame_from(axis, up, anchor)
    elif mode == 'rnap':
        # align on the RNA-DNA hybrid: RNA plus the template bases paired with it
        rna = [ch for ch in chains if ch['kind'] == 'r'][0]
        dch = [ch for ch in chains if ch['kind'] == 'd']
        rc1 = np.array([a['p'] for r in rna['res'] for a in r['atoms'] if a['name'] == "C1'"])
        tr = cKDTree(rc1)
        tmpl = min(dch, key=lambda ch: min(tr.query(a['p'])[0] for r in ch['res'] for a in r['atoms'] if a['name'] == "C1'"))
        paired = [a['p'] for r in tmpl['res'] if any(tr.query(a['p'])[0] < 12.5 for a in r['atoms'] if a['name'] == "C1'") for a in r['atoms']]
        hyb = np.vstack([np.array([a['p'] for r in rna['res'] for a in r['atoms']]), np.array(paired)])
        c, V = pca(hyb); axis = V[0]
        if (rc1[-1] - rc1[0]) @ axis < 0: axis = -axis      # RNA grows 5'->3' along +X
        anchor = c + ((rc1[-1] - c) @ axis) * axis          # active site: the RNA 3' end
        R, o = frame_from(axis, prot.mean(0) - anchor, anchor)
        meta.update(template=tmpl['id'], rna=rna['id'], hybridBp=len([1 for r in tmpl['res'] if any(tr.query(a['p'])[0] < 12.5 for a in r['atoms'] if a['name'] == "C1'")]))
    elif mode == 'ring':
        ca = coords(chains, {'p'}, {'CA'}); c, V = pca(ca)
        R, o = frame_from(V[2], V[0], c)
    elif mode == 'nucleosome':
        dch = [ch for ch in chains if ch['kind'] == 'd']
        fr = bp_frames(dch[0], dch[1])
        O = np.array([f[1] for f in fr if f]); c, V = pca(O)
        z = V[2] if len(O) > 20 else V[1]
        mid = fr[len(fr) // 2][1]
        dyad = mid - c; dyad -= (dyad @ z) * z
        R = np.array([np.cross(-unit(dyad), unit(z)), -unit(dyad), unit(z)]); o = c
        meta['frames'] = [None if f is None else [round(float(v), 3) for v in list(R @ (f[1] - o)) + list(R @ f[0][:, 0]) + list(R @ f[0][:, 1]) + list(R @ f[0][:, 2])] for f in fr]
        meta['strand1'] = dch[0]['id']
    else:
        pts = prot if len(prot) else nuc; c, V = pca(pts); R, o = frame_from(V[0], V[1], c)
    # flatten atoms
    names, nidx, el, xyz, out_chains = [], {}, [], [], []
    counts = {'protein': {}, 'nucleic': {}}
    for ch in chains:
        ss = dssp_lite(ch['res']) if ch['kind'] == 'p' else ''
        rows = []
        for k, r in enumerate(ch['res']):
            start = len(el)
            for a in r['atoms']:
                if a['name'] not in nidx: nidx[a['name']] = len(names); names.append(a['name'])
                e1 = a['el'] if a['el'] in ('C', 'N', 'O', 'S', 'P') else 'X'
                el.append(e1); xyz.append(R @ (np.array(a['p']) - o))
                grp = counts['protein' if ch['kind'] == 'p' else 'nucleic']; grp[e1] = grp.get(e1, 0) + 1
            rows.append([r['resn'], r['resi'], start, len(el) - start] + ([ss[k]] if ss else []))
        seq = ''.join((AA1 if ch['kind'] == 'p' else NUC1).get(r['resn'], 'X') for r in ch['res'])
        out_chains.append(dict(id=ch['id'], kind=ch['kind'], seq=seq, res=rows))
    X = np.array(xyz)
    q = np.round(X * 10).astype(np.int16)
    assert np.abs(X * 10).max() < 32760
    nm = np.array([nidx[a['name']] for ch in chains for r in ch['res'] for a in r['atoms']], dtype=np.uint8)
    title = ' '.join(e['title'])
    pr = X[[i for i, x in enumerate(el)]] if len(X) else X
    data = dict(id=pid, title=title, chains=out_chains, names=names, el=''.join(el),
                nm=base64.b64encode(nm.tobytes()).decode(), xyz=base64.b64encode(q.astype('<i2').tobytes()).decode(),
                counts=counts, radius=round(float(np.linalg.norm(X, axis=1).max()), 1),
                center=[round(float(v), 1) for v in X.mean(0)], **meta)
    json.dump(data, open(f'{OUTDIR}/{pid}.json', 'w'), separators=(',', ':'))
    ss_all = ''.join(r[4] for ch in out_chains if ch['kind'] == 'p' for r in ch['res'])
    print(f"{pid:5s} {mode:11s} atoms {len(el):6d} chains {len(out_chains):2d} "
          f"[{' '.join(ch['id'] + ':' + ch['kind'] + str(len(ch['res'])) for ch in out_chains)[:90]}] "
          f"H {ss_all.count('H')} E {ss_all.count('E')} r={data['radius']}")

if __name__ == '__main__':
    import os
    os.makedirs(OUTDIR, exist_ok=True)
    for e in parse(SRC).values():
        process(e)
