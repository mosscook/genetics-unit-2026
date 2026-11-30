// ---------- proteins ----------
function blob(color, opacity = .45) { return new THREE.MeshStandardMaterial({ color, transparent: true, opacity, roughness: .35, metalness: 0, depthWrite: false, emissive: color, emissiveIntensity: .15 }); }
// ---------- real protein structures (Protein Data Bank) ----------
const AA3TO1 = { ALA:'A', ARG:'R', ASN:'N', ASP:'D', CYS:'C', GLN:'Q', GLU:'E', GLY:'G', HIS:'H', ILE:'I', LEU:'L', LYS:'K', MET:'M', PHE:'F', PRO:'P', SER:'S', THR:'T', TRP:'W', TYR:'Y', VAL:'V', MSE:'M' };
const NUC3TO1 = { DA:'A', DC:'C', DG:'G', DT:'T', DU:'U', A:'A', C:'C', G:'G', U:'U' };
const PBACK = new Set(['N', 'CA', 'C', 'O', 'OXT']);
const ENAME = { C: 'carbon', N: 'nitrogen', O: 'oxygen', S: 'sulfur', P: 'phosphorus' };
const PDB_INFO = {
  '1ERI': { name: 'EcoRI', color: 0x46d1c6, note: 'EcoRI bound to its DNA site' },
  '2GXA': { name: 'Helicase', color: 0xff8f5a, note: 'Papillomavirus E1 helicase, a ring of six proteins around single-stranded DNA' },
  '1A36': { name: 'Topoisomerase I', color: 0x9b8cff, note: 'Human topoisomerase I clamped around DNA' },
  '1DDE': { name: 'Primase', color: 0xff6fb8, note: 'E. coli DnaG primase core' },
  '1T7P': { name: 'DNA polymerase', color: 0x46d1c6, note: 'T7 DNA polymerase on a primer and template' },
  '1AXC': { name: 'Sliding clamp', color: 0xc9d4ff, note: 'Human PCNA clamp, a ring of three identical proteins' },
  '1X9N': { name: 'DNA ligase', color: 0xffd166, note: 'Human DNA ligase I wrapped around nicked DNA' },
  '1I6H': { name: 'RNA polymerase II', color: 0x46d1c6, note: 'Yeast RNA polymerase II copying DNA into RNA' },
  '1KX5': { name: 'Nucleosome', color: 0x9fb4d8, note: 'Eight histones with 147 base pairs of DNA wrapped around them',
    chainColors: { A: 0x5b8cff, E: 0x5b8cff, B: 0x4fd18b, F: 0x4fd18b, C: 0xf5c542, G: 0xf5c542, D: 0xff6b6b, H: 0xff6b6b } },
  '1EYG': { name: 'Single-strand binding protein', color: 0x8fb3ff, note: 'E. coli SSB bound to single-stranded DNA' },
  '1YTB': { name: 'TATA-binding protein', color: 0xa78bfa, note: 'Yeast TBP bending a TATA box' },
  '4OO8': { name: 'Cas9', color: 0x7dd3fc, note: 'Cas9 with its guide RNA and target DNA' },
  '5F9R': { name: 'Cas9', color: 0x4a8cff, note: 'Cas9 R-loop: the guide RNA paired with its target DNA, both blades in place to cut' },
  '1TEZ': { name: 'Photolyase', color: 0x86efac, note: 'Photolyase holding a UV-damaged DNA site' },
  '1E3M': { name: 'MutS', color: 0xfca5a5, note: 'E. coli MutS clamped on a G·T mismatch' },
  '4HNA': { name: 'Kinesin on its track', color: 0x4a8cff, note: 'A human kinesin head (blue) sitting on one α–β tubulin pair (greens), caught as it uses ATP',
    chainColors: { K: 0x4a8cff, A: 0xa8dcb4, B: 0x5fb37a } },
  '3KIN': { name: 'Kinesin heads', color: 0x4a8cff, note: 'Two rat kinesin heads joined by the start of their stalk, as they sit when not on a track',
    chainColors: { A: 0x4a8cff, B: 0x4a8cff, C: 0x7cc4ff, D: 0x7cc4ff } },
  '3ZFW': { name: 'Kinesin light chain', color: 0xff9f1c, note: 'The cargo hook of a kinesin light chain (orange) gripping a short piece of a cargo protein (purple)',
    chainColors: { A: 0xff9f1c, X: 0xd77bff } },
  '4HHB': { name: 'Hemoglobin', color: 0xff8a8a, note: 'Human hemoglobin: two α chains (red) and two β chains (blue)',
    chainColors: { A: 0xff8a8a, C: 0xff8a8a, B: 0x8ab4ff, D: 0x8ab4ff } },
};
const PDATA = {};
function b64bytes(str) { const bin = atob(str), u = new Uint8Array(bin.length); for (let i = 0; i < bin.length; i++) u[i] = bin.charCodeAt(i); return u; }
function loadProtein(id) {
  if (PDATA[id]) return PDATA[id];
  const file = (window.PROT_ALIAS && window.PROT_ALIAS[id]) || id;
  return (PDATA[id] = fetch(`proteins/${file}.json`).then(r => { if (!r.ok) throw new Error('HTTP ' + r.status); return r.json(); }).then(j => decodeProtein(id, j)));
}
function decodeProtein(id, j) {
  const xb = b64bytes(j.xyz), q = new Int16Array(xb.buffer, 0, xb.length >> 1);
  const pos = new Float32Array(q.length); for (let i = 0; i < q.length; i++) pos[i] = q[i] / 10;
  const n = q.length / 3;
  const P = { id, j, info: PDB_INFO[id] || { name: id, color: 0x9aa8bf, note: '' }, n, pos, el: j.el, nm: b64bytes(j.nm), names: j.names,
    chains: j.chains, res: [], chainRes: [], atomRes: new Int32Array(n) };
  j.chains.forEach((c, ci) => {
    const r0 = P.res.length;
    c.res.forEach(r => { const ri = P.res.length; P.res.push({ ci, resn: r[0], resi: r[1], start: r[2], n: r[3], ss: r[4] || '' }); for (let a = r[2]; a < r[2] + r[3]; a++) P.atomRes[a] = ri; });
    P.chainRes.push([r0, P.res.length]);
  });
  const box = new THREE.Box3(), v = new THREE.Vector3();
  for (let i = 0; i < n; i++) box.expandByPoint(v.set(pos[3 * i], pos[3 * i + 1], pos[3 * i + 2]));
  P.center = box.getCenter(new THREE.Vector3()); P.radius = box.getSize(v).length() / 2;
  if (j.frames) {
    P.frameM = j.frames.map(f => f && new THREE.Matrix4().makeBasis(new THREE.Vector3(f[3], f[4], f[5]), new THREE.Vector3(f[6], f[7], f[8]), new THREE.Vector3(f[9], f[10], f[11])).setPosition(f[0], f[1], f[2]));
    for (let i = 1; i < P.frameM.length; i++) if (!P.frameM[i] && P.frameM[i - 1]) P.frameM[i] = P.frameM[i - 1].clone().multiply(new THREE.Matrix4().makeTranslation(0, 0, RISE)).multiply(new THREE.Matrix4().makeRotationZ(TW));
  }
  return P;
}
const aName = (P, i) => P.names[P.nm[i]];
const apos = (P, i, out) => out.set(P.pos[3 * i], P.pos[3 * i + 1], P.pos[3 * i + 2]);
function findAtom(P, ri, name) { const r = P.res[ri]; for (let a = r.start; a < r.start + r.n; a++) if (aName(P, a) === name) return a; return -1; }
function protBonds(P) {
  if (P.bonds) return P.bonds;
  const out = [], pos = P.pos;
  const d2 = (a, b) => { const x = pos[3 * a] - pos[3 * b], y = pos[3 * a + 1] - pos[3 * b + 1], z = pos[3 * a + 2] - pos[3 * b + 2]; return x * x + y * y + z * z; };
  P.res.forEach((r, ri) => {
    for (let a = r.start; a < r.start + r.n; a++) for (let b = a + 1; b < r.start + r.n; b++) {
      const lim = P.el[a] === 'S' || P.el[b] === 'S' ? 1.95 : 1.75;
      if (d2(a, b) < lim * lim) out.push(a, b);
    }
    const nx = P.res[ri + 1];
    if (nx && nx.ci === r.ci) {
      const prot = P.chains[r.ci].kind === 'p';
      const a = findAtom(P, ri, prot ? 'C' : "O3'"), b = findAtom(P, ri + 1, prot ? 'N' : 'P');
      if (a >= 0 && b >= 0 && d2(a, b) < 4) out.push(a, b);
    }
  });
  return (P.bonds = new Uint32Array(out));
}
function chainColor(P, ci) {
  const c = P.chains[ci], m = P.info.chainColors;
  if (m && m[c.id[0]] !== undefined) return m[c.id[0]];
  let k = 0; for (let i = 0; i < ci; i++) if (P.chains[i].kind === 'p') k++;
  return k % 2 ? new THREE.Color(P.info.color).lerp(new THREE.Color(0xffffff), .32).getHex() : P.info.color;
}
function nucChainColor(P, ci) {
  if (P.chains[ci].kind === 'r') return COL.strand.RNA;
  let k = 0; for (let i = 0; i < ci; i++) if (P.chains[i].kind === 'd') k++;
  return k % 2 ? COL.strand.S2 : COL.strand.S1;
}
function protAtomColor(P, i, scheme) {
  const r = P.res[P.atomRes[i]], kind = P.chains[r.ci].kind, nm = aName(P, i);
  if (scheme === 'element') return COL.elem[P.el[i]] !== undefined ? COL.elem[P.el[i]] : COL.elem.X;
  if (kind === 'p') return scheme === 'part' ? (PBACK.has(nm) ? COL.part.sugar : COL.part.base) : chainColor(P, r.ci);
  if (scheme === 'part') return COL.part[PHOS.has(nm) ? 'phosphate' : SUGAR.has(nm) ? 'sugar' : 'base'];
  if (scheme === 'strand') return nucChainColor(P, r.ci);
  return PHOS.has(nm) || SUGAR.has(nm) ? COL.neutral : COL.base[NUC3TO1[r.resn] || 'A'];
}
function resColor(P, ri, scheme) {
  const r = P.res[ri];
  if (P.chains[r.ci].kind !== 'p') return scheme === 'part' ? COL.part.phosphate : scheme === 'strand' ? nucChainColor(P, r.ci) : COL.neutral;
  return scheme === 'part' ? COL.part.sugar : chainColor(P, r.ci);
}
// tube / ribbon sweep along a smooth curve through points
function catmull(Pout, Tout, p0, p1, p2, p3, t) {
  const t2 = t * t, t3 = t2 * t;
  for (const k of ['x', 'y', 'z']) {
    const a = p0[k], b = p1[k], c = p2[k], d = p3[k];
    Pout[k] = .5 * (2 * b + (-a + c) * t + (2 * a - 5 * b + 4 * c - d) * t2 + (-a + 3 * b - 3 * c + d) * t3);
    Tout[k] = .5 * ((-a + c) + 2 * (2 * a - 5 * b + 4 * c - d) * t + 3 * (-a + 3 * b - 3 * c + d) * t2);
  }
}
function sweep(out, pts, dvs, prof, colf) {
  const n = pts.length; if (n < 2) return;
  const K = 8, SUB = 5, base0 = out.pos.length / 3;
  const Pp = new THREE.Vector3(), T = new THREE.Vector3(), W = new THREE.Vector3(), Nn = new THREE.Vector3(), S = new THREE.Vector3(), t3 = new THREE.Vector3(), c = new THREE.Color();
  let rings = 0;
  for (let i = 0; i < n; i++) {
    const last = i === n - 1;
    for (let sub = 0; sub < (last ? 1 : SUB); sub++) {
      const t = sub / SUB;
      if (last) { Pp.copy(pts[i]); T.subVectors(pts[i], pts[i - 1]); }
      else catmull(Pp, T, pts[Math.max(i - 1, 0)], pts[i], pts[i + 1], pts[Math.min(i + 2, n - 1)], t);
      T.normalize();
      S.copy(dvs[i]).lerp(dvs[Math.min(i + 1, n - 1)], last ? 0 : t);
      W.copy(S).addScaledVector(T, -S.dot(T));
      if (W.lengthSq() < 1e-6) W.set(-T.y, T.x, 0).addScalar(1e-3);
      W.normalize(); Nn.crossVectors(T, W);
      const [a, b] = prof(i, t); c.setHex(colf(i, t));
      for (let k = 0; k < K; k++) {
        const th = k / K * Math.PI * 2, ca = Math.cos(th), sa = Math.sin(th);
        out.pos.push(Pp.x + W.x * ca * a + Nn.x * sa * b, Pp.y + W.y * ca * a + Nn.y * sa * b, Pp.z + W.z * ca * a + Nn.z * sa * b);
        t3.copy(W).multiplyScalar(ca / a).addScaledVector(Nn, sa / b).normalize(); out.nrm.push(t3.x, t3.y, t3.z);
        out.col.push(c.r, c.g, c.b);
      }
      rings++;
    }
  }
  for (let j = 0; j < rings - 1; j++) for (let k = 0; k < K; k++) {
    const a = base0 + j * K + k, b = base0 + j * K + (k + 1) % K;
    out.idx.push(a, a + K, b, b, a + K, b + K);
  }
}
function toGeometry(out) {
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.Float32BufferAttribute(out.pos, 3));
  g.setAttribute('normal', new THREE.Float32BufferAttribute(out.nrm, 3));
  g.setAttribute('color', new THREE.Float32BufferAttribute(out.col, 3));
  g.setIndex(out.idx); g.computeBoundingSphere(); return g;
}
function ribbonGeometry(P, scheme) {
  const out = { pos: [], nrm: [], col: [], idx: [] };
  const v = () => new THREE.Vector3();
  P.chains.forEach((ch, ci) => {
    if (ch.kind !== 'p') return;
    const [r0, r1] = P.chainRes[ci];
    let seg = [];
    const flush = () => {
      if (seg.length >= 2) {
        const pts = seg.map(x => x.ca), dvs = seg.map(x => x.d);
        for (let i = 1; i < dvs.length; i++) if (dvs[i].dot(dvs[i - 1]) < 0) dvs[i].negate();
        const ss = seg.map(x => P.res[x.ri].ss);
        sweep(out, pts, dvs, (i, t) => {
          const k = t < .5 ? i : Math.min(i + 1, ss.length - 1), cur = ss[k];
          if (ss[i] === 'E' && ss[i + 1] !== 'E' && i + 1 < ss.length) return [1.75 * (1 - t) + .35 * t, .3];
          if (cur === 'H') return [1.4, .3];
          if (cur === 'E') return [1.1, .3];
          return [.45, .45];
        }, (i, t) => resColor(P, seg[t < .5 ? i : Math.min(i + 1, seg.length - 1)].ri, scheme));
      }
      seg = [];
    };
    for (let ri = r0; ri < r1; ri++) {
      const a = findAtom(P, ri, 'CA'), c = findAtom(P, ri, 'C'), o = findAtom(P, ri, 'O');
      if (a < 0) { flush(); continue; }
      const ca = apos(P, a, v());
      if (seg.length && seg[seg.length - 1].ca.distanceTo(ca) > 4.3) flush();
      const d = c >= 0 && o >= 0 ? apos(P, o, v()).sub(apos(P, c, v())).normalize() : (seg.length ? seg[seg.length - 1].d.clone() : v().set(0, 1, 0));
      seg.push({ ri, ca, d });
    }
    flush();
  });
  return out.pos.length ? toGeometry(out) : null;
}
function nucleicCartoon(P, scheme) {
  const out = { pos: [], nrm: [], col: [], idx: [] }, acc = new Acc(), v = () => new THREE.Vector3();
  P.chains.forEach((ch, ci) => {
    if (ch.kind === 'p') return;
    const [r0, r1] = P.chainRes[ci], pts = [], dvs = [], ris = [];
    for (let ri = r0; ri < r1; ri++) {
      const pa = findAtom(P, ri, 'P') >= 0 ? findAtom(P, ri, 'P') : findAtom(P, ri, "C4'"), c1 = findAtom(P, ri, "C1'");
      if (pa < 0 || c1 < 0) continue;
      const pp = apos(P, pa, v()); if (pts.length && pts[pts.length - 1].distanceTo(pp) > 9) continue;
      pts.push(pp); dvs.push(apos(P, c1, v()).sub(pp).normalize()); ris.push(ri);
      const b = NUC3TO1[P.res[ri].resn] || 'A', edge = findAtom(P, ri, PURINE[b] ? 'N1' : 'N3'), c5 = findAtom(P, ri, 'C5');
      if (edge >= 0 && c5 >= 0) {
        const C1 = apos(P, c1, v()), E = apos(P, edge, v()), dir = v().subVectors(E, C1), len = dir.length(); dir.normalize();
        const nrm = apos(P, c5, v()).sub(C1).cross(dir).normalize(), wid = v().crossVectors(dir, nrm).normalize();
        const m = new THREE.Matrix4().makeBasis(wid, dir, nrm); m.scale(v().set(PURINE[b] ? 2.7 : 2.3, len, .8)); m.setPosition(v().copy(C1).addScaledVector(dir, len / 2));
        acc.add(BOX, m, scheme === 'part' ? COL.part.base : scheme === 'strand' ? nucChainColor(P, ci) : COL.base[b]);
      }
    }
    sweep(out, pts, dvs, () => [.8, .8], i => scheme === 'part' ? COL.part.phosphate : scheme === 'strand' ? nucChainColor(P, ci) : COL.neutral);
  });
  const g = new THREE.Group();
  if (out.pos.length) g.add(new THREE.Mesh(toGeometry(out), ribbonMat));
  if (acc.n) g.add(new THREE.Mesh(acc.build(), material));
  return g;
}
const SPH_PS = new THREE.SphereGeometry(1, 10, 8), SPH_PB = new THREE.SphereGeometry(1, 8, 6), CYL_P = new THREE.CylinderGeometry(1, 1, 1, 6, 1, true);
const protMat = new THREE.MeshStandardMaterial({ roughness: .5, metalness: .02 });
const ribbonMat = new THREE.MeshStandardMaterial({ vertexColors: true, roughness: .45, metalness: .02, side: THREE.DoubleSide });
const ghostMat = new THREE.MeshStandardMaterial({ vertexColors: true, roughness: .4, transparent: true, opacity: .28, depthWrite: false, side: THREE.DoubleSide });
const hlMat = new THREE.MeshStandardMaterial({ color: 0xffb547, emissive: 0xffb547, emissiveIntensity: .35, roughness: .4 });
const selMatP = new THREE.MeshStandardMaterial({ color: 0xffffff, emissive: 0xffffff, emissiveIntensity: .25, roughness: .4 });
function residueSpheres(P, ris, mat, k) {
  const atoms = []; ris.forEach(ri => { const r = P.res[ri]; for (let a = r.start; a < r.start + r.n; a++) atoms.push(a); });
  const im = new THREE.InstancedMesh(SPH_PS, mat, Math.max(1, atoms.length)); im.frustumCulled = false;
  const m = new THREE.Matrix4(), q = new THREE.Quaternion(), s = new THREE.Vector3(), p = new THREE.Vector3();
  atoms.forEach((a, i) => { const r = (VDW[P.el[a]] || 1.7) * k; im.setMatrixAt(i, m.compose(apos(P, a, p), q, s.set(r, r, r))); });
  if (!atoms.length) im.count = 0;
  return im;
}
function buildProtContent(P, style, scheme, opts) {
  const g = new THREE.Group(), inc = [];
  P.res.forEach(r => { if (opts.chains === 'protein' && P.chains[r.ci].kind !== 'p') return; for (let a = r.start; a < r.start + r.n; a++) inc.push(a); });
  g.userData.inc = inc;
  if (style === 'cartoon') {
    const rg = ribbonGeometry(P, scheme); if (rg) g.add(new THREE.Mesh(rg, opts.ghost ? (opts.mats ? opts.mats.ghost : ghostMat) : (opts.mats ? opts.mats.ribbon : ribbonMat)));
    if (opts.chains !== 'protein') g.add(nucleicCartoon(P, scheme));
  } else {
    const space = style === 'space';
    const sph = new THREE.InstancedMesh(space ? SPH_PS : SPH_PB, opts.mats ? opts.mats.atoms : protMat, Math.max(1, inc.length)); sph.frustumCulled = false; sph.setColorAt(0, new THREE.Color(1, 1, 1));
    const m = new THREE.Matrix4(), q = new THREE.Quaternion(), sc = new THREE.Vector3(), p = new THREE.Vector3(), c = new THREE.Color();
    inc.forEach((a, k) => {
      const e = P.el[a], r = space ? (VDW[e] || 1.7) : (e === 'P' ? .55 : e === 'S' ? .5 : .4);
      sph.setMatrixAt(k, m.compose(apos(P, a, p), q, sc.set(r, r, r))); sph.setColorAt(k, c.setHex(protAtomColor(P, a, scheme)));
    });
    if (!inc.length) sph.count = 0;
    g.add(sph);
    if (!space) {
      const B = protBonds(P), keep = new Uint8Array(P.n); inc.forEach(a => { keep[a] = 1; });
      const list = []; for (let i = 0; i < B.length; i += 2) if (keep[B[i]] && keep[B[i + 1]]) list.push(B[i], B[i + 1]);
      const cyl = new THREE.InstancedMesh(CYL_P, opts.mats ? opts.mats.atoms : protMat, Math.max(1, list.length)); cyl.frustumCulled = false; cyl.setColorAt(0, new THREE.Color(1, 1, 1));
      const a = new THREE.Vector3(), b = new THREE.Vector3(), mid = new THREE.Vector3(), d = new THREE.Vector3();
      for (let i = 0, k = 0; i < list.length; i += 2) {
        apos(P, list[i], a); apos(P, list[i + 1], b); mid.addVectors(a, b).multiplyScalar(.5);
        for (const [e, ai] of [[a, list[i]], [b, list[i + 1]]]) {
          d.subVectors(mid, e); const len = d.length(); q.setFromUnitVectors(UP, d.multiplyScalar(1 / len));
          cyl.setMatrixAt(k, m.compose(p.addVectors(e, mid).multiplyScalar(.5), q, sc.set(.16, len, .16))); cyl.setColorAt(k, c.setHex(protAtomColor(P, ai, scheme))); k++;
        }
      }
      if (!list.length) cyl.count = 0;
      g.add(cyl);
    }
  }
  if (opts.hl && opts.hl.length) g.add(residueSpheres(P, opts.hl, hlMat, 1.08));
  return g;
}
function disposeTree(o) { o.traverse(x => { if (x.isInstancedMesh && x.dispose) x.dispose(); if (x.geometry && x.geometry !== SPH_PS && x.geometry !== SPH_PB && x.geometry !== CYL_P && x.geometry !== BOX) x.geometry.dispose(); }); }
const PVIEWS = new Set();
class ProtView {
  constructor(id, opts) {
    this.id = id; this.opts = opts; this.group = opts.group || new THREE.Group(); this.content = null; this.P = null; this.sel = null;
    if (!opts.group) root.add(this.group);
    if (!opts.always) opts.mats = { ribbon: ribbonMat.clone(), ghost: ghostMat.clone(), atoms: protMat.clone() };
    PVIEWS.add(this);
    loadProtein(id).then(P => {
      if (this.dead) return;
      this.P = P;
      if (opts.hlSpec) opts.hl = P.res.map((r, ri) => opts.hlSpec.some(h => P.chains[r.ci].id === h.c && r.resi === h.r) ? ri : -1).filter(x => x >= 0);
      this.refresh();
      if (opts.onLoad) opts.onLoad(P);
    }).catch(err => { this.failed = true; if (opts.onFail) opts.onFail(err); });
  }
  get real() { return !!this.P && (this.opts.always || state.protMode === 'ribbon' || state.protMode === 'atoms'); }
  refresh() {
    if (this.content) { this.group.remove(this.content); disposeTree(this.content); this.content = null; }
    if (this.selMesh) { this.group.remove(this.selMesh); this.selMesh.dispose && this.selMesh.dispose(); this.selMesh = null; }
    if (this.real) {
      const style = this.opts.ghost || (!this.opts.always && state.protMode === 'ribbon') ? 'cartoon' : state.style;
      this.content = buildProtContent(this.P, style, style === 'cartoon' && state.scheme === 'element' ? 'strand' : state.scheme, this.opts);
      this.group.add(this.content);
      if (this.sel != null) this.setSel(this.sel);
    }
    if (this.opts.blobObj) this.opts.blobObj.visible = !this.real;
    touch();
  }
  setSel(ri) {
    if (this.selMesh) { this.group.remove(this.selMesh); this.selMesh.dispose && this.selMesh.dispose(); this.selMesh = null; }
    this.sel = ri;
    if (ri != null && this.content) { this.selMesh = residueSpheres(this.P, [ri], selMatP, 1.12); this.group.add(this.selMesh); }
    touch();
  }
  setDim(dim) {
    if (!this.opts.mats || this.dim === dim) return;
    this.dim = dim;
    const { ribbon, ghost, atoms } = this.opts.mats;
    for (const m of [ribbon, atoms]) { m.transparent = dim; m.opacity = dim ? .13 : 1; m.depthWrite = !dim; m.needsUpdate = true; }
    ghost.opacity = dim ? .08 : .28; ghost.needsUpdate = true;
    touch();
  }
  dispose() { this.dead = true; PVIEWS.delete(this); if (!this.opts.group) root.remove(this.group); if (this.content) disposeTree(this.content); }
}
const _px = new THREE.Vector3(), _py = new THREE.Vector3(), _pz = new THREE.Vector3(), _pm = new THREE.Matrix4();
function setPose(pg, pos, xDir, yDir) {
  _px.copy(xDir).normalize(); _py.copy(yDir).addScaledVector(_px, -yDir.dot(_px));
  if (_py.lengthSq() < 1e-8) _py.set(0, 0, 1);
  _py.normalize(); _pz.crossVectors(_px, _py);
  _pm.makeBasis(_px, _py, _pz); pg.group.quaternion.setFromRotationMatrix(_pm); pg.group.position.copy(pos);
}
const V3 = (x, y, z) => new THREE.Vector3(x, y, z);
function protein(name, color, build, labelOffset, pdb, popts) {
  popts = popts || {};
  const group = new THREE.Group(); group.visible = false; root.add(group);
  const blobObj = new THREE.Group(); build(blobObj, color); group.add(blobObj);
  if (popts.ring) blobObj.rotation.y = Math.PI / 2;
  if (popts.blobOffset) blobObj.position.copy(popts.blobOffset);
  const pg = { name, group, blobObj, want: false, labelOffset: labelOffset || V3(0, 14, 0) };
  if (pdb) pg.view = new ProtView(pdb, Object.assign({ chains: 'protein', group, blobObj }, popts));
  pg.show = on => { pg.want = on; group.visible = on && state.protMode !== 'hidden'; };
  pg.dispose = () => { root.remove(group); if (pg.view) pg.view.dispose(); };
  pg.tag = addTag(name, 'protein', out => {
    if (!group.visible) return null;
    return out.copy(pg.view && pg.view.real && popts.labelReal ? popts.labelReal : pg.labelOffset).add(group.position);
  }, hex(color));
  return pg;
}
const shapes = {
  ring(g, c, R = 9, r = 2.8, lobes = 6) {
    const mat = blob(c, .55);
    for (let i = 0; i < lobes; i++) { const a = i / lobes * Math.PI * 2; const s = new THREE.Mesh(new THREE.SphereGeometry(r * 1.35, 14, 10), mat); s.position.set(Math.cos(a) * R, Math.sin(a) * R, 0); g.add(s); }
  },
  torus(g, c, R = 12.5, r = 2.6) { g.add(new THREE.Mesh(new THREE.TorusGeometry(R, r, 10, 36), blob(c, .55))); },
  hand(g, c) {
    const mat = blob(c, .42);
    [[0, 0, 0, 9], [6, 6, 2, 6.5], [-5, 6, -3, 6], [2, -5, 6, 5.5]].forEach(([x, y, z, r]) => { const s = new THREE.Mesh(new THREE.SphereGeometry(r, 18, 14), mat); s.position.set(x, y, z); g.add(s); });
  },
  small(g, c) { const mat = blob(c, .55); [[0, 0, 0, 5], [4, 3, 1, 3.5]].forEach(([x, y, z, r]) => { const s = new THREE.Mesh(new THREE.SphereGeometry(r, 16, 12), mat); s.position.set(x, y, z); g.add(s); }); },
  clamp2(g, c) { const mat = blob(c, .45); [-1, 1].forEach(sg => { const s = new THREE.Mesh(new THREE.SphereGeometry(8, 18, 14), mat); s.position.set(0, 4, sg * 8); s.scale.set(1, .8, 1); g.add(s); }); },
  rnap(g, c) {
    const shell = new THREE.Mesh(new THREE.SphereGeometry(1, 28, 20), blob(c, .26)); shell.scale.set(24, 21, 21); g.add(shell);
    const lobe = new THREE.Mesh(new THREE.SphereGeometry(1, 20, 14), blob(c, .3)); lobe.scale.set(11, 9, 9); lobe.position.set(-6, 14, 10); g.add(lobe);
  },
  dimer(g, c) {
    g.userData.lobes = [];
    [-1, 1].forEach(sg => { const s = new THREE.Mesh(new THREE.SphereGeometry(1, 22, 16), blob(c, .45)); s.scale.set(12, 11, 8); s.position.set(0, 0, sg * 22); g.add(s); g.userData.lobes.push(s); });
  },
  octamer(g) {
    const cols = [0x5b8cff, 0x4fd18b, 0xf5c542, 0xff6b6b];
    for (let layer = -1; layer <= 1; layer += 2) for (let i = 0; i < 4; i++) {
      const a = i / 4 * Math.PI * 2 + (layer > 0 ? Math.PI / 4 : 0);
      const s = new THREE.Mesh(new THREE.SphereGeometry(1, 20, 16), blob(cols[i], .7));
      s.scale.set(14, 14, 10); s.position.set(Math.cos(a) * 17, Math.sin(a) * 17, layer * 8); g.add(s);
    }
  },
  flash(g) { const s = new THREE.Mesh(new THREE.SphereGeometry(3, 16, 12), new THREE.MeshBasicMaterial({ color: 0xffffff, transparent: true, opacity: .9, depthWrite: false })); g.add(s); },
};
function orientAlong(group, phi) { _m.makeRotationZ(phi); _m2.makeRotationY(Math.PI / 2); _m.multiply(_m2); group.quaternion.setFromRotationMatrix(_m); }

