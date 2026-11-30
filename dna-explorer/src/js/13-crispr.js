// CRISPR-Cas9 ------------------------------------------------------------
// Every pose below is a measured structure. Only the motion between them is interpolated.
const C9 = (() => {
  const d = CAS9_DATA, SC = d.scale;
  const dec = s => {
    const bin = atob(s), u = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) u[i] = bin.charCodeAt(i);
    const iv = new Int16Array(u.buffer), f = new Float32Array(iv.length);
    for (let i = 0; i < iv.length; i++) f[i] = iv[i] / SC;
    return f;
  };
  const prot = {}, sg = {};
  for (const k in d.prot) prot[k] = dec(d.prot[k]);
  for (const k in d.sgrna) sg[k] = dec(d.sgrna[k]);
  return { nP: d.n, nS: d.sgRes.length, dom: d.dom, prot, sg, dockRms: d.dockRms };
})();
const C9COL = { REC: 0x4a8cff, RuvC: 0xff9f1c, HNH: 0xff5a5f, PI: 0xb08cff, BH: 0x4fd6c2 };
const C9_ORDER = ['apo', 'rna', 'target', 'rloop'];
let c9Obj = null;
function c9Count() { return Math.ceil(C9.nP / QUAL[state.quality].c9step) + C9.nS; }
function cas9Obj() {
  if (c9Obj && c9Obj.tier !== state.quality) { root.remove(c9Obj.grp); c9Obj.mesh.geometry.dispose(); c9Obj.mesh.material.dispose(); c9Obj = null; }
  if (!c9Obj) {
    const q = QUAL[state.quality];
    const g = new THREE.SphereGeometry(1, q.c9[0], q.c9[1]);
    g.setAttribute('color', new THREE.Float32BufferAttribute(new Float32Array(g.attributes.position.count * 3).fill(1), 3));
    // translucent, like the app's other proteins, so the DNA stays readable through it
    const mat = new THREE.MeshStandardMaterial({ vertexColors: true, roughness: .62, metalness: 0,
      transparent: true, opacity: .42, depthWrite: false });
    const step = q.c9step, nShown = Math.ceil(C9.nP / step);
    const mesh = new THREE.InstancedMesh(g, mat, nShown + C9.nS);
    mesh.frustumCulled = false;
    mesh.renderOrder = 2;
    const c = new THREE.Color();
    for (let i = 0; i < nShown; i++) mesh.setColorAt(i, c.setHex(C9COL[C9.dom[i * step]] || C9COL.REC));
    for (let i = 0; i < C9.nS; i++) mesh.setColorAt(nShown + i, c.setHex(COL.strand.RNA));
    if (mesh.instanceColor) mesh.instanceColor.needsUpdate = true;
    const grp = new THREE.Group(); grp.add(mesh);
    c9Obj = { grp, mesh, tier: state.quality, step, nShown };
  }
  root.add(c9Obj.grp);
  return c9Obj;
}
// u runs 0..3 along apo -> rna -> target -> rloop
function c9Pose(C, u, rnaIn, rProt) {
  const i = clamp(Math.floor(u), 0, 2), t = clamp(u - i);
  const A = C9.prot[C9_ORDER[i]], B = C9.prot[C9_ORDER[i + 1]];
  const step = C.step, rp = rProt * (step > 1 ? 1.28 : 1);   // fewer beads, each a little larger
  for (let j = 0; j < C.nShown; j++) {
    const o = j * step * 3;
    _v1.set(lerp(A[o], B[o], t), lerp(A[o + 1], B[o + 1], t), lerp(A[o + 2], B[o + 2], t));
    _m.compose(_v1, _q.identity(), _s.set(rp, rp, rp));
    C.mesh.setMatrixAt(j, _m);
  }
  const sA = C9.sg[C9_ORDER[Math.max(1, i)]], sB = C9.sg[C9_ORDER[Math.max(1, i + 1)]], sr = 3.3 * rnaIn;
  for (let j = 0, o = 0; j < C9.nS; j++, o += 3) {
    _v1.set(lerp(sA[o], sB[o], t), lerp(sA[o + 1], sB[o + 1], t), lerp(sA[o + 2], sB[o + 2], t));
    _m.compose(_v1, _q.identity(), _s.set(sr, sr, sr));
    C.mesh.setMatrixAt(C.nShown + j, _m);
  }
  C.mesh.instanceMatrix.needsUpdate = true;
}
// the base-pair frame Cas9 was docked into: slides helically along the DNA for fractional kf
function c9Frame(out, kf) {
  out.copy(R_AX); _m2.makeRotationZ(TW * kf); out.multiply(_m2);
  out.setPosition((kf - (M.N - 1) / 2) * RISE, 0, 0);
  return out;
}
// any base followed by GG, with room for a 20-letter protospacer in front of it
function findPAM(seq) {
  for (let i = 20; i + 2 < seq.length; i++) if (seq[i + 1] === 'G' && seq[i + 2] === 'G') return i;
  return -1;
}
PROCS.crispr = {
  title: 'Cutting with CRISPR–Cas9', duration: 44, scheme: 'base', style: 'cartoon',
  setup(P) {
    if (findPAM(state.seq) < 0) setSequence('cas9');   // needs a PAM with 20 letters in front of it
    buildIdeal(state.seq);
    const pam = P.pam = findPAM(M.seq);
    P.ps = pam - 20;
    P.cutAt = pam - 4;                 // blunt break, 3 letters from the PAM
    P.cuts = M.links.filter(l =>
      (l.a === M.S1[P.cutAt] && l.b === M.S1[P.cutAt + 1]) ||
      (l.a === M.S2[P.cutAt + 1] && l.b === M.S2[P.cutAt]));
    P.C = cas9Obj();
    P.prot = {
      fH: protein('HNH cuts here', 0xff5a5f, shapes.flash, new THREE.Vector3(-17, -17, 0)),
      fR: protein('RuvC cuts here', 0xff9f1c, shapes.flash, new THREE.Vector3(19, 16, 0)),
    };
    P.prot.fH.frame = P.prot.fR.frame = false;
    P.proteins = [{ group: P.C.grp, frame: true, radius: 52 }, ...Object.values(P.prot)];
    P.c9tag = addTag('Cas9', 'protein', out => P.C.grp.visible ? out.copy(P.C.grp.position).add(_v3.set(0, 46, 0)) : null, hex(C9COL.REC));
    P.steps = [
      [0, 'Cas9 starts empty. A guide RNA (purple) drops in, and the whole protein closes around it — the arm that grips the target swings about 30 Å.'],
      [.15, 'Now it searches. Cas9 slides along the DNA hunting for a PAM: any letter followed by GG. No PAM, no cut. That is how bacteria avoid cutting their own CRISPR files.'],
      [.33, 'PAM found. Cas9 grips it and pries the helix open, bending it about 30°.'],
      [.46, 'The guide RNA zips onto the matching strand, 20 letters, starting from the PAM. The other strand is pushed aside. Three strands together like this is called an R-loop.'],
      [.68, 'Both blades fire at once: HNH (red) cuts the strand held by the guide, RuvC (orange) cuts the pushed-aside strand. The break is blunt, 3 letters from the PAM.'],
      [.80, 'Now the cell repairs it. Quick, sloppy repair usually adds or drops a few letters, which breaks the gene — that is how CRISPR switches something off. Give the cell a template and it can copy in new sequence instead.'],
    ];
  },
  apply(P, p) {
    const N = M.N, pam = P.pam, ps = P.ps;
    const load = smooth(.02, .13, p);
    const scan = smooth(.15, .32, p);
    const latch = smooth(.33, .46, p);
    const zipT = smooth(.46, .66, p);
    const sep = smooth(.78, .95, p);
    // Cas9: pose, then slide into place along the helix
    const C = P.C;
    C.grp.visible = p > .015 && state.protMode !== 'hidden';
    c9Pose(C, load + latch + zipT, smooth(.02, .12, p), 3.0);
    const kf = lerp(pam - 17, pam, ease(scan));
    c9Frame(_fr, kf);
    _fr.premultiply(_m.makeTranslation(0, 74 * (1 - load), 26 * (1 - load)));
    _fr.decompose(C.grp.position, C.grp.quaternion, _v2);
    // DNA: Cas9 bends the helix ~30 deg at the PAM; it relaxes once the backbone is cut
    const bend = 30 * Math.PI / 180 * (latch * .45 + zipT * .55) * (1 - sep);
    const px = (pam - (N - 1) / 2) * RISE, zip = latch * .15 + zipT * 1.05;
    const o = 15 * sep;
    for (let k = 0; k < N; k++) {
      straightFrame(_fr, k);
      if (k < pam && bend) {
        _m.makeTranslation(px, 0, 0); _m2.makeRotationZ(bend); _m.multiply(_m2);
        _m2.makeTranslation(-px, 0, 0); _m.multiply(_m2);
        _fr.premultiply(_m);
      }
      // the R-loop opens from the PAM end outwards
      let open = 0;
      if (k >= ps && k < pam) open = clamp((zip - (pam - 1 - k) / 20) * 7);
      setNuc(M.S1[k], _fr, 10 * open);
      setNuc(M.S2[k], _fr, -1.2 * open);
      if (o) {
        _m.makeTranslation(k <= P.cutAt ? -o : o, 0, 0);
        M.S1[k].matrix.premultiply(_m); M.S2[k].matrix.premultiply(_m);
      }
      M.S1[k].pair.on = open < .5;
    }
    P.cuts.forEach(l => { l.cut = p >= .70; });
    // cut flashes on the two scissile phosphates
    const fl = p >= .68 && p < .78, pulse = fl ? 1 + Math.sin((p - .68) * 70) * .35 : 0;
    [[P.prot.fH, M.S2[P.cutAt + 1]], [P.prot.fR, M.S1[P.cutAt]]].forEach(([pg, n]) => {
      pg.show(fl);
      if (fl) { atomWorld(n, "O3'", pg.group.position) || atomWorld(n, 'P', pg.group.position); pg.group.scale.setScalar(pulse); }
    });
    stripMarks((b, n, k) => {
      b.classList.toggle('site', k >= ps && k < pam);
      b.classList.toggle('pam', k >= pam && k <= pam + 2);
      b.classList.toggle('cutL', p >= .70 && k === P.cutAt);
    });
  },
};

