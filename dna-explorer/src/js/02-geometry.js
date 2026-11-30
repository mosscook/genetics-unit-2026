// ---------- nucleotide definitions (geometry sources) ----------
const DEFS = {};
function makeDef(key, base, isRNA, list) {
  const atoms = list.map(([n, x, y, z]) => ({ n, e: n[0], p: new THREE.Vector3(x, y, z), part: PHOS.has(n) ? 'phosphate' : SUGAR.has(n) ? 'sugar' : 'base' }));
  const idx = {}; atoms.forEach((a, i) => { idx[a.n] = i; });
  const pairs = [...BACKBONE, ...BASEBONDS[base]];
  if (isRNA) pairs.push(["C2'", "O2'"]);
  const bonds = pairs.filter(([a, b]) => idx[a] !== undefined && idx[b] !== undefined).map(([a, b]) => [idx[a], idx[b]]);
  const cen = (part) => { const v = new THREE.Vector3(); let c = 0; atoms.forEach(a => { if (a.part === part) { v.add(a.p); c++; } }); return v.multiplyScalar(1 / Math.max(c, 1)); };
  const all = new THREE.Vector3(); atoms.forEach(a => all.add(a.p)); all.multiplyScalar(1 / atoms.length);
  DEFS[key] = { key, base, isRNA, atoms, idx, bonds, baseC: cen('base'), sugarC: cen('sugar'), center: all };
  return DEFS[key];
}
for (const b of 'ATGC') makeDef('d' + b, b, false, D.templates[b]);
for (const b of 'AUGC') makeDef('r' + b, b, true, [...D.templates[b === 'U' ? 'U' : b], ["O2'", ...D.templates.O2p]]);
const TPL_C = DEFS.dA.center.clone(); TPL_C.z = 0;

// ---------- geometry building ----------
let SPH_LO, SPH_HI, CYL, CYL_CAP;
const BOX = new THREE.BoxGeometry(1, 1, 1);
function buildBaseGeometry() {
  const q = QUAL[state.quality], seg = state.quality === 'light' ? 7 : 10;
  [SPH_LO, SPH_HI, CYL, CYL_CAP].forEach(g => g && g.dispose());
  SPH_LO = new THREE.SphereGeometry(1, q.lo[0], q.lo[1]);
  SPH_HI = new THREE.SphereGeometry(1, q.hi[0], q.hi[1]);
  CYL = new THREE.CylinderGeometry(1, 1, 1, seg, 1, true);
  CYL_CAP = new THREE.CylinderGeometry(1, 1, 1, seg, 1, false);
}
buildBaseGeometry();

class Acc {
  constructor() { this.pos = []; this.nrm = []; this.col = []; this.idx = []; this.n = 0; }
  add(geo, mat, hex) {
    const p = geo.attributes.position, nr = geo.attributes.normal, ix = geo.index;
    const nm = new THREE.Matrix3().getNormalMatrix(mat);
    const c = new THREE.Color(hex), v = new THREE.Vector3();
    for (let i = 0; i < p.count; i++) {
      v.fromBufferAttribute(p, i).applyMatrix4(mat); this.pos.push(v.x, v.y, v.z);
      v.fromBufferAttribute(nr, i).applyMatrix3(nm).normalize(); this.nrm.push(v.x, v.y, v.z);
      this.col.push(c.r, c.g, c.b);
    }
    for (let i = 0; i < ix.count; i++) this.idx.push(ix.getX(i) + this.n);
    this.n += p.count;
  }
  build() {
    const g = new THREE.BufferGeometry();
    g.setAttribute('position', new THREE.Float32BufferAttribute(this.pos, 3));
    g.setAttribute('normal', new THREE.Float32BufferAttribute(this.nrm, 3));
    g.setAttribute('color', new THREE.Float32BufferAttribute(this.col, 3));
    g.setIndex(this.idx);
    g.computeBoundingSphere();
    return g;
  }
}
const sphM = (p, r) => new THREE.Matrix4().compose(p, _q.identity(), _s.set(r, r, r));
function cylM(a, b, r) {
  const d = new THREE.Vector3().subVectors(b, a); const len = d.length();
  const q = new THREE.Quaternion().setFromUnitVectors(UP, d.multiplyScalar(1 / len));
  return new THREE.Matrix4().compose(new THREE.Vector3().addVectors(a, b).multiplyScalar(.5), q, new THREE.Vector3(r, len, r));
}
function atomColor(def, a, scheme) {
  if (scheme === 'element') return COL.elem[a.e];
  if (scheme === 'base') return a.part === 'base' ? COL.base[def.base] : COL.neutral;
  if (scheme === 'part') return COL.part[a.part];
  return 0xffffff;
}
const GEO = {};
function nucGeometry(key, style, scheme) {
  const ck = key + '|' + style + '|' + scheme;
  if (GEO[ck]) return GEO[ck];
  const def = DEFS[key], A = def.atoms, acc = new Acc();
  if (style === 'space') {
    A.forEach(a => acc.add(SPH_HI, sphM(a.p, VDW[a.e]), atomColor(def, a, scheme)));
  } else if (style === 'ball') {
    A.forEach(a => acc.add(SPH_LO, sphM(a.p, a.e === 'P' ? .55 : .4), atomColor(def, a, scheme)));
    def.bonds.forEach(([i, j]) => {
      const mid = new THREE.Vector3().addVectors(A[i].p, A[j].p).multiplyScalar(.5);
      acc.add(CYL, cylM(A[i].p, mid, .16), atomColor(def, A[i], scheme));
      acc.add(CYL, cylM(mid, A[j].p, .16), atomColor(def, A[j], scheme));
    });
  } else {
    const g = n => def.idx[n] !== undefined ? A[def.idx[n]].p : null;
    const P = g('P') || g("O5'"), C4 = g("C4'"), O3 = g("O3'"), C1 = g("C1'");
    const pur = !!PURINE[def.base];
    const edge = g(pur ? 'N1' : 'N3'), c5 = g('C5');
    const phosC = scheme === 'part' ? COL.part.phosphate : scheme === 'strand' ? 0xffffff : COL.neutral;
    const sugC = scheme === 'part' ? COL.part.sugar : scheme === 'strand' ? 0xffffff : COL.neutral;
    const baseC = scheme === 'part' ? COL.part.base : scheme === 'strand' ? 0xe8eef8 : COL.base[def.base];
    const mid = new THREE.Vector3().addVectors(P, C4).multiplyScalar(.5);
    acc.add(SPH_LO, sphM(P, 1.15), phosC);
    acc.add(CYL, cylM(P, mid, .75), phosC);
    acc.add(CYL, cylM(mid, C4, .75), sugC);
    acc.add(SPH_LO, sphM(C4, .75), sugC);
    acc.add(CYL, cylM(C4, O3, .75), sugC);
    acc.add(SPH_LO, sphM(O3, .75), phosC);
    acc.add(CYL, cylM(C4, C1, .5), sugC);
    // base slab from C1' to its pairing edge
    const dir = new THREE.Vector3().subVectors(edge, C1); const len = dir.length() - .35; dir.normalize();
    const nrm = new THREE.Vector3().subVectors(c5, C1).cross(dir).normalize();
    const wid = new THREE.Vector3().crossVectors(dir, nrm).normalize();
    const m = new THREE.Matrix4().makeBasis(wid, dir, nrm);
    m.scale(new THREE.Vector3(pur ? 2.7 : 2.3, len, .8));
    m.setPosition(new THREE.Vector3().copy(C1).addScaledVector(dir, len / 2));
    acc.add(BOX, m, baseC);
  }
  return (GEO[ck] = acc.build());
}

