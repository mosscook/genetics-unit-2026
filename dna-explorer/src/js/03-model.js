// ---------- model ----------
let M = null;           // current model
const meshes = {};      // key -> {mesh, nucs}
const material = new THREE.MeshStandardMaterial({ vertexColors: true, roughness: .5, metalness: .02 });
const linkMat = new THREE.MeshStandardMaterial({ roughness: .5, metalness: .02 });
const hbMat = new THREE.MeshBasicMaterial({ color: 0xe8f0ff, transparent: true, opacity: .8 });
let linkMesh = null, hbMesh = null, axisMesh = null;

function codonFrame(seq) { const i = seq.indexOf('ATG'); return i >= 0 ? i % 3 : 0; }
function newModel(kind, seq) {
  const frame = codonFrame(seq), gapCum = new Int32Array(seq.length);
  for (let k = 1; k < seq.length; k++) gapCum[k] = gapCum[k - 1] + ((k - frame) % 3 === 0 ? 1 : 0);
  return { kind, seq, N: seq.length, frame, gapCum, nucs: [], links: [], pairs: [], S1: [], S2: [], extra: {} };
}
// a codon starts here (and gets a space before it), except at the very first letter
const codonBreak = k => k > 0 && M.frame !== undefined && (k - M.frame) % 3 === 0;
function gapX(k) {
  const g = state.codonGap; if (!g || state.proc || !M || !M.gapCum || !M.N) return 0;
  const i = Math.max(0, Math.min(M.N - 1, Math.floor(k)));
  return (M.gapCum[i] - M.gapCum[M.N - 1] / 2) * g;
}
const gapPx = () => Math.round(state.codonGap * 1.2);
const stripCols = (left, right) => `${left}px ` + Array.from({ length: M.N }, (_, k) => (CELL + (codonBreak(k) ? gapPx() : 0)) + 'px').join(' ') + ` ${right}px`;
const gm = k => codonBreak(k) && gapPx() ? `margin-left:${gapPx()}px;` : '';
function addNuc(o) { o.id = M.nucs.length; o.matrix = new THREE.Matrix4(); o.on = true; o.primer = false; o.flip = !!o.flip; M.nucs.push(o); return o; }
function addLink(a, b) { const l = { a, b, cut: false }; M.links.push(l); return l; }
function addPair(a, b) {
  let key = a.base + '-' + b.base, list = HBONDS[key], swap = false;
  if (!list) { list = HBONDS[b.base + '-' + a.base]; swap = true; }
  const pr = { a, b, on: true, hb: (list || []).map(([x, y]) => swap ? [y, x] : [x, y]) };
  M.pairs.push(pr); return pr;
}
const xOf = k => (k - (M.N - 1) / 2) * RISE + gapX(k);

function buildIdeal(seq) {
  M = newModel('ideal', seq);
  for (let k = 0; k < M.N; k++) {
    M.S1.push(addNuc({ strand: 'S1', base: seq[k], key: 'd' + seq[k], k }));
    M.S2.push(addNuc({ strand: 'S2', base: COMP[seq[k]], key: 'd' + COMP[seq[k]], k, flip: true }));
  }
  for (let k = 0; k < M.N; k++) {
    if (k + 1 < M.N) addLink(M.S1[k], M.S1[k + 1]);
    if (k > 0) addLink(M.S2[k], M.S2[k - 1]);
    M.S1[k].pair = addPair(M.S1[k], M.S2[k]); M.S2[k].pair = M.S1[k].pair;
  }
  layoutStraight();
}
function layoutCrystal() {
  for (let k = 0; k < M.N; k++) { const tx = gapX(k); M.S1[k].matrix.makeTranslation(tx, 0, 0); M.S2[k].matrix.makeTranslation(tx, 0, 0); }
}
function buildCrystal() {
  const seq = 'CGCGAATTCGCG';
  M = newModel('crystal', seq);
  const byKey = {};
  D.crystal.forEach((r, i) => { const key = 'x' + i; if (!DEFS[key]) makeDef(key, r.n, false, r.a); byKey[r.c + r.i] = key; });
  for (let k = 0; k < 12; k++) {
    M.S1.push(addNuc({ strand: 'S1', base: seq[k], key: byKey['A' + (k + 1)], k }));
    M.S2.push(addNuc({ strand: 'S2', base: COMP[seq[k]], key: byKey['B' + (24 - k)], k }));
  }
  for (let k = 0; k < 12; k++) {
    if (k + 1 < 12) addLink(M.S1[k], M.S1[k + 1]);
    if (k > 0) addLink(M.S2[k], M.S2[k - 1]);
    M.S1[k].pair = addPair(M.S1[k], M.S2[k]); M.S2[k].pair = M.S1[k].pair;
  }
  layoutCrystal();
}

function buildAlleles(list) {
  M = newModel('alleles', list[0].seq);
  M.phi = 0;
  M.dups = list.map((d, di) => {
    const S1 = [], S2 = [];
    for (let k = 0; k < M.N; k++) {
      S1.push(addNuc({ strand: 'S1', base: d.seq[k], key: 'd' + d.seq[k], k, dup: di, allele: d.key }));
      S2.push(addNuc({ strand: 'S2', base: COMP[d.seq[k]], key: 'd' + COMP[d.seq[k]], k, dup: di, allele: d.key, flip: true }));
    }
    for (let k = 0; k < M.N; k++) {
      if (k + 1 < M.N) addLink(S1[k], S1[k + 1]);
      if (k > 0) addLink(S2[k], S2[k - 1]);
      S1[k].pair = S2[k].pair = addPair(S1[k], S2[k]);
    }
    return Object.assign({}, d, { S1, S2 });
  });
  M.S1 = M.dups[0].S1; M.S2 = M.dups[0].S2;
  M.diffs = [];
  for (let k = 0; k < M.N; k++) if (M.dups.some(d => d.seq[k] !== M.dups[0].seq[k])) {
    M.diffs.push(k); M.dups.forEach(d => { d.S1[k].focus = d.S2[k].focus = true; });
  }
  M.focusOn = M.diffs.length > 0;
  layoutAlleles();
}
function layoutAlleles() {
  M.dups.forEach(d => {
    for (let k = 0; k < M.N; k++) {
      _fr.copy(R_AX); _m.makeRotationZ(TW * k + M.phi); _fr.multiply(_m); _fr.setPosition(xOf(k), d.y, 0);
      setNuc(d.S1[k], _fr); setNuc(d.S2[k], _fr);
    }
  });
}
function codonsOf(seq) { const out = []; for (let i = 0; i + 2 < seq.length; i += 3) out.push({ c: seq.slice(i, i + 3), aa: aaOf(seq.slice(i, i + 3)) }); return out; }

// frame helpers
function straightFrame(out, k) { out.copy(R_AX); _m.makeRotationZ(TW * k); out.multiply(_m); out.setPosition(xOf(k), 0, 0); return out; }
function angFrame(out, x, y, z, phi, k) { out.makeRotationZ(phi).multiply(R_AX); _m.makeRotationZ(TW * k); out.multiply(_m); out.setPosition(x, y, z); return out; }
function basisFrame(out, pos, X, Y, Z, k) { out.makeBasis(X, Y, Z); _m.makeRotationZ(TW * k); out.multiply(_m); out.setPosition(pos); return out; }
function setNuc(n, frame, sy) {
  n.matrix.copy(frame);
  if (sy) { _m.makeTranslation(0, sy, 0); n.matrix.multiply(_m); }
  if (n.flip) n.matrix.multiply(FLIP);
  n.on = true;
}
function flyIn(n, t) {
  if (t >= 1) return;
  const e = 1 - Math.pow(1 - clamp(t), 3);
  const c = DEFS[n.key].center;
  const s = .3 + .7 * e;
  _m.makeTranslation(c.x, c.y, c.z); _m2.makeScale(s, s, s); _m.multiply(_m2); _m2.makeTranslation(-c.x, -c.y, -c.z); _m.multiply(_m2);
  n.matrix.multiply(_m);
  const a = n.id * 2.399;
  _m.makeTranslation(Math.cos(a) * 14 * (1 - e), (8 + Math.sin(a) * 10) * (1 - e) * (n.strand === 'N2' ? -1 : 1), Math.sin(a * 1.7) * 14 * (1 - e));
  n.matrix.premultiply(_m);
}
const _fr = new THREE.Matrix4();
function layoutStraight() {
  for (let k = 0; k < M.N; k++) { straightFrame(_fr, k); setNuc(M.S1[k], _fr); setNuc(M.S2[k], _fr); M.S1[k].pair.on = true; }
}

