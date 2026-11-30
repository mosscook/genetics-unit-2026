// Kinesin: four genes, one walking machine ------------------------------------
// Measured: kinesin head on alpha/beta tubulin (4HNA), light-chain TPR + cargo peptide (3ZFW).
// Drawn to known size, not measured: the 70 nm stalk, the light chains' stalk-binding part,
// chromosomes (icons; gene positions to scale), ribosomes and the cargo vesicle.
const KN = (() => {
  const d = KIN_DATA, SC = d.scale;
  const dec = s => {
    const bin = atob(s), u = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) u[i] = bin.charCodeAt(i);
    const iv = new Int16Array(u.buffer), f = [];
    for (let i = 0; i < iv.length; i += 3) f.push(new THREE.Vector3(iv[i] / SC, iv[i + 1] / SC, iv[i + 2] / SC));
    return f;
  };
  const coarse = c => ({ c: dec(c.c), r: c.r });
  const cen = a => a.reduce((s, v) => s.add(v), new THREE.Vector3()).multiplyScalar(1 / a.length);
  const K = {
    head: dec(d.head.xyz), headSeq: d.head.seq,
    alpha: dec(d.alpha.xyz), beta: dec(d.beta.xyz), aSeq: d.alpha.seq, bSeq: d.beta.seq,
    cA: { full: coarse(d.alpha.full), lite: coarse(d.alpha.lite) }, cB: { full: coarse(d.beta.full), lite: coarse(d.beta.lite) },
    tpr: dec(d.tpr.xyz), tprSeq: d.tpr.seq,
  };
  K.headC = cen(K.head); K.aC = cen(K.alpha); K.bC = cen(K.beta); K.tprC = cen(K.tpr);
  return K;
})();
const KN_PF = 13, KN_R = 105, KN_DIMER = 82, KN_HELIX = 3 * 41 / 13, KN_L = 16, KN_S0 = 3, KN_STEPS = 6;
const KN_STALK = 700, KN_STALK_RES = 467, KN_LCOIL = 120, KN_LIFT = 330;
const KN_COL = { heavy: 0x4a8cff, heavy2: 0x7cc4ff, light: 0xff9f1c, light2: 0xffc66e, alpha: 0xa8dcb4, beta: 0x5fb37a,
  mrna: 0xd77bff, ribo: 0x8592a8, chrom: 0x9aa8bf, vesicle: 0xd77bff };
// Genes: GRCh38 positions (Mb) from NCBI; chromosome lengths and centromeres approximate.
const KN_GENES = [
  { id: 'TUBB', chr: 6, len: 170.8, cen: 59.8, at: 30.7, col: KN_COL.beta, what: 'β-tubulin' },
  { id: 'KIF5B', chr: 10, len: 133.8, cen: 40.6, at: 32.0, col: KN_COL.heavy, what: 'heavy chain' },
  { id: 'TUBA1A', chr: 12, len: 133.3, cen: 35.5, at: 49.2, col: KN_COL.alpha, what: 'α-tubulin' },
  { id: 'KLC1', chr: 14, len: 107.0, cen: 17.2, at: 103.6, col: KN_COL.light, what: 'light chain' },
];
const knMat = new THREE.MeshStandardMaterial({ vertexColors: true, roughness: .55, metalness: 0 });
const knV = Array.from({ length: 8 }, () => new THREE.Vector3());
const knM = [new THREE.Matrix4(), new THREE.Matrix4(), new THREE.Matrix4(), new THREE.Matrix4()];
const knQ = [new THREE.Quaternion(), new THREE.Quaternion()];
function knSeg() { const q = QUAL[state.quality]; return state.quality === 'light' ? [6, 4] : state.quality === 'standard' ? [8, 6] : q.c9; }
function knBeads(n) {
  const s = knSeg(), g = new THREE.SphereGeometry(1, s[0], s[1]);
  g.setAttribute('color', new THREE.Float32BufferAttribute(new Float32Array(g.attributes.position.count * 3).fill(1), 3));
  const m = new THREE.InstancedMesh(g, knMat, Math.max(1, n)); m.frustumCulled = false;
  m.setColorAt(0, new THREE.Color(1, 1, 1)); m.count = n; return m;
}
// microtubule wall: dimer (i along the tube, j around it), 13 protofilaments, B-lattice with seam
function knDimer(out, i, j) {
  const phi = j / KN_PF * Math.PI * 2, c = Math.cos(phi), s = Math.sin(phi);
  out.makeBasis(knV[5].set(1, 0, 0), knV[6].set(0, c, s), knV[7].set(0, -s, c));
  out.setPosition((i - (KN_L - 1) / 2) * KN_DIMER + j * KN_HELIX - 6 * KN_HELIX, KN_R * c, KN_R * s);
  return out;
}
// a gently wandering random coil, so a new chain spills out of the ribosome instead of a straight line
function knCoil(n, start, toward, seed) {
  let x = seed * 9301 + 49297;
  const rnd = () => { x = (x * 9301 + 49297) % 233280; return x / 233280 - .5; };
  const out = [start.clone()], dir = toward.clone().sub(start).normalize(), cur = dir.clone(), r = new THREE.Vector3();
  for (let k = 1; k < n; k++) {
    r.set(rnd(), rnd(), rnd()).normalize();
    cur.multiplyScalar(.62).addScaledVector(r, .7).addScaledVector(dir, .2).normalize();
    out.push(out[k - 1].clone().addScaledVector(cur, 3.8));
  }
  return out;
}
function knChromosome(g, gene) {
  const H = gene.len * 4, cy = H / 2 - gene.cen * 4, mat = new THREE.MeshStandardMaterial({ color: KN_COL.chrom, roughness: .7, transparent: true, opacity: 1 });
  const arm = (y0, y1) => {        // y0 above y1: a rod with rounded ends
    const a = y0 - 34, b = Math.min(a, y1 + 34);
    if (a - b > 1) { const m = new THREE.Mesh(new THREE.CylinderGeometry(34, 34, a - b, 16), mat); m.position.y = (a + b) / 2; g.add(m); }
    [a, b].forEach(y => { const e = new THREE.Mesh(new THREE.SphereGeometry(34, 16, 10), mat); e.position.y = y; g.add(e); });
  };
  arm(H / 2, cy + 18); arm(cy - 18, -H / 2);
  const cm = new THREE.Mesh(new THREE.SphereGeometry(22, 14, 10), mat); cm.position.y = cy; g.add(cm);
  const bandMat = new THREE.MeshStandardMaterial({ color: gene.col, emissive: gene.col, emissiveIntensity: .5, roughness: .4 });
  const band = new THREE.Mesh(new THREE.CylinderGeometry(41, 41, 18, 20), bandMat); band.position.y = H / 2 - gene.at * 4; g.add(band);
  return { mat, band, bandMat, top: H / 2, bandY: band.position.y };
}
function knRibosome(color) {
  const g = new THREE.Group(), mat = new THREE.MeshStandardMaterial({ color, roughness: .6, transparent: true, opacity: .85 });
  const big = new THREE.Mesh(new THREE.SphereGeometry(1, 20, 14), mat); big.scale.set(100, 92, 92); big.position.x = 40; g.add(big);
  const small = new THREE.Mesh(new THREE.SphereGeometry(1, 18, 12), mat); small.scale.set(62, 78, 74); small.position.x = -78; g.add(small);
  g.userData.mat = mat; return g;
}
PROCS.kinesin = {
  title: 'Kinesin: four genes, one machine', duration: 72,
  label: () => 'Kinesin · PDB 4HNA + 3ZFW',
  setup(P) {
    M = newModel('none', '');
    P.G = new THREE.Group(); root.add(P.G);
    P.camWas = [camera.near, camera.far, controls.maxDistance]; camera.near = 8; camera.far = 24000; camera.updateProjectionMatrix(); controls.maxDistance = Infinity;
    // chromosomes, mRNA, ribosomes -------------------------------------------------
    P.chrom = KN_GENES.map((gene, gi) => {
      const g = new THREE.Group(); g.position.set(-2620 + gi * 230, 560, 0); P.G.add(g);
      const c = knChromosome(g, gene); c.g = g; c.gene = gene;
      c.bandW = g.position.clone().add(V3(0, c.bandY, 0));
      return c;
    });
    const RX = -1500;
    P.ribo = { H1: V3(RX, 1300, 0), H2: V3(RX, 1060, 0), L1: V3(RX, 760, 0), L2: V3(RX, 520, 0), TA: V3(RX, 230, 0), TB: V3(RX, -10, 0) };
    const geneOf = { KIF5B: ['H1', 'H2'], KLC1: ['L1', 'L2'], TUBA1A: ['TA'], TUBB: ['TB'] };
    P.mrna = P.chrom.map((c, gi) => {
      const rs = geneOf[c.gene.id].map(k => P.ribo[k]), b = c.bandW, x0 = RX - 58;
      const pts = [b.clone().add(V3(44, 0, 0)), V3((b.x + x0) / 2, (b.y + rs[0].y) / 2 + 60, 40), V3(x0, rs[0].y + 150, 0)];
      rs.forEach(r => pts.push(V3(x0, r.y, 0)));
      pts.push(V3(x0, rs[rs.length - 1].y - 150, 0));
      const curve = new THREE.CatmullRomCurve3(pts), geo = new THREE.TubeGeometry(curve, 140, 5, 6, false);
      const mesh = new THREE.Mesh(geo, new THREE.MeshStandardMaterial({ color: KN_COL.mrna, roughness: .5 }));
      mesh.userData.total = geo.index.count; P.G.add(mesh);
      return { mesh, curve, t0: .125 + gi * .012 };
    });
    P.ribos = Object.entries(P.ribo).map(([k, pos]) => { const g = knRibosome(KN_COL.ribo); g.position.copy(pos); g.visible = false; P.G.add(g); return { k, g }; });
    // chains: where each folds, and the poses it passes through -----------------------
    const exitOf = k => P.ribo[k].clone().add(V3(150, 0, 0));
    const fold = { H1: V3(-1000, 1300, 0), H2: V3(-1000, 1060, 0), L1: V3(-980, 760, 0), L2: V3(-980, 520, 0), TA: V3(-1040, 230, 0), TB: V3(-1040, -10, 0) };
    P.fold = fold;
    const chains = [
      { k: 'H1', gene: 'KIF5B', parts: [['headA', KN.head.length], ['stalk0', KN_STALK_RES]], t: [.20, .36], col: KN_COL.heavy },
      { k: 'H2', gene: 'KIF5B', parts: [['headB', KN.head.length], ['stalk1', KN_STALK_RES]], t: [.215, .375], col: KN_COL.heavy2 },
      { k: 'L1', gene: 'KLC1', parts: [['lcoil0', KN_LCOIL], ['tprA', KN.tpr.length]], t: [.205, .33], col: KN_COL.light },
      { k: 'L2', gene: 'KLC1', parts: [['lcoil1', KN_LCOIL], ['tprB', KN.tpr.length]], t: [.22, .345], col: KN_COL.light2 },
      { k: 'TA', gene: 'TUBA1A', parts: [['alpha', KN.alpha.length]], t: [.21, .33], col: KN_COL.alpha, tub: true },
      { k: 'TB', gene: 'TUBB', parts: [['beta', KN.beta.length]], t: [.225, .345], col: KN_COL.beta, tub: true },
    ];
    const local = {
      headA: KN.head, headB: KN.head, alpha: KN.alpha, beta: KN.beta, tprA: KN.tpr, tprB: KN.tpr,
      stalk0: Array.from({ length: KN_STALK_RES }, (_, k) => { const y = k * 1.5, th = y / 148 * Math.PI * 2; return V3(4.9 * Math.cos(th), y, 4.9 * Math.sin(th)); }),
      stalk1: Array.from({ length: KN_STALK_RES }, (_, k) => { const y = k * 1.5, th = y / 148 * Math.PI * 2 + Math.PI; return V3(4.9 * Math.cos(th), y, 4.9 * Math.sin(th)); }),
      lcoil0: Array.from({ length: KN_LCOIL }, (_, k) => { const y = 500 + k * 1.5, th = k * 1.75; return V3(12 + 2.3 * Math.cos(th), y, 2.3 * Math.sin(th)); }),
      lcoil1: Array.from({ length: KN_LCOIL }, (_, k) => { const y = 500 + k * 1.5, th = k * 1.75; return V3(-12 + 2.3 * Math.cos(th), y, 2.3 * Math.sin(th)); }),
    };
    P.chains = chains; P.local = local;
    const beads = { kin: [], tub: [] };
    chains.forEach((ch, ci) => {
      ch.n = ch.parts.reduce((s, [, n]) => s + n, 0);
      ch.U = knCoil(ch.n, exitOf(ch.k), fold[ch.k], ci + 3);
      let i = 0;
      ch.parts.forEach(([dom, n]) => { for (let q = 0; q < n; q++, i++) (ch.tub ? beads.tub : beads.kin).push({ ch, i, dom, L: local[dom][q], col: ch.col }); });
    });
    P.beads = beads;
    P.focus = { c: V3(-2270, 560, 0), r: 620 };
    P.tag = {};
    P.chrom.forEach((c, gi) => addTag(`chr ${c.gene.chr} · ${c.gene.id}`, 'protein', out => P.p < .36 ? out.copy(c.g.position).add(V3(0, c.top + (gi % 2 ? 150 : 70), 0)) : null, hex(c.gene.col)));
    addTag('mRNA', 'protein', out => P.p > .15 && P.p < .4 ? out.copy(P.mrna[1].curve.getPoint(.35)) : null, hex(KN_COL.mrna));
    addTag('Ribosomes', 'protein', out => P.p > .19 && P.p < .4 ? out.copy(P.ribo.H1).add(V3(0, 150, 0)) : null, hex(KN_COL.ribo));
    [['H1', 'Heavy chain', KN_COL.heavy], ['L1', 'Light chain', KN_COL.light], ['TA', 'α-tubulin', KN_COL.alpha], ['TB', 'β-tubulin', KN_COL.beta]].forEach(([k, t, c]) =>
      addTag(t, 'protein', out => P.p > .3 && P.p < .5 ? out.copy(fold[k]).add(V3(0, 120, 0)) : null, hex(c)));
    addTag('Kinesin-1', 'protein', out => P.p > .53 && P.p < .7 && P.J ? out.copy(P.J).add(V3(-140, 60, 0)) : null, hex(KN_COL.heavy));
    const tagM = new THREE.Matrix4();
    addTag('Microtubule track', 'protein', out => P.p > .52 && P.p < .92 ? out.setFromMatrixPosition(knDimer(tagM, KN_L - 2, 3)).add(V3(0, 60, 90)) : null, hex(KN_COL.beta));
    addTag('Cargo', 'protein', out => P.p > .64 && P.vesC && P.vesMesh.visible ? out.copy(P.vesC).add(V3(0, 290, 0)) : null, hex(KN_COL.vesicle));
    P.atpTag = addTag('ATP', 'note', out => P.atp ? out.copy(P.atp) : null, '#ffd166');
    addTag('Stalk · about 70 nm', 'protein', out => P.p > .9 && P.J && P.C ? out.copy(P.J).lerp(P.C, .5).add(V3(60, 0, 0)) : null, hex(KN_COL.heavy));
    this.build(P);
    P.proteins = [{ group: P.G, frame: false, dispose: () => { root.remove(P.G); disposeTree(P.G); camera.near = P.camWas[0]; camera.far = P.camWas[1]; controls.maxDistance = P.camWas[2]; camera.updateProjectionMatrix(); } }];
    P.steps = [
      [0, 'Kinesin is a motor that hauls cargo along tracks inside your cells. Its parts come from four genes on four different chromosomes.'],
      [.08, 'KIF5B (chromosome 10) codes for the heavy chain, KLC1 (14) for the light chain, TUBA1A (12) and TUBB (6) for α- and β-tubulin, the track. Chromosomes are icons; each gene sits at its real position along its chromosome.'],
      [.13, 'Each gene is copied into messenger RNA, which leaves the nucleus and meets ribosomes. Several ribosomes can read one mRNA at the same time.'],
      [.2, 'Ribosomes read the codons and chain amino acids together: 963 for the heavy chain, 573 for the light chain, about 450 for each tubulin.'],
      [.38, 'Each chain folds into its working shape. Every ball is one amino acid. The heads, light-chain hooks and tubulins sit where X-ray crystallography measured them.'],
      [.5, 'The parts assemble. Two heavy chains twist their tails into a long stalk, and two light chains clip on near the top. α and β tubulin pair up and stack into the 13 strands of a hollow microtubule.'],
      [.63, 'The light chains grab cargo: a bubble of membrane holding things the cell needs somewhere else. Then the two heads land on the track.'],
      [.7, 'It walks hand over hand. The front head binds ATP, and the back head swings 16 nm forward to the next spot. The whole motor moves 8 nm per ATP, about 100 steps a second.'],
      [.9, 'Zoom out: a stalk about 70 nm long links the heads to the cargo. Four genes, read and translated, built a machine that walks.'],
    ];
  },
  build(P) {
    ['KB', 'TB', 'LB', 'vesMesh'].forEach(k => { if (P[k]) { P.G.remove(P[k]); P[k].geometry.dispose(); if (P[k].dispose) P[k].dispose(); } });
    P.KB = knBeads(P.beads.kin.length); P.TB = knBeads(P.beads.tub.length);
    const c = new THREE.Color();
    P.beads.kin.forEach((b, i) => P.KB.setColorAt(i, c.setHex(b.col)));
    P.beads.tub.forEach((b, i) => P.TB.setColorAt(i, c.setHex(b.col)));
    const tier = state.quality === 'full' ? 'full' : 'lite';
    P.lat = { a: KN.cA[tier], b: KN.cB[tier] };
    const per = P.lat.a.c.length + P.lat.b.c.length;
    P.LB = knBeads(KN_L * KN_PF * per);
    let k = 0;
    for (let i = 0; i < KN_L; i++) for (let j = 0; j < KN_PF; j++) {
      P.lat.a.c.forEach(() => P.LB.setColorAt(k++, c.setHex(KN_COL.alpha)));
      P.lat.b.c.forEach(() => P.LB.setColorAt(k++, c.setHex(KN_COL.beta)));
    }
    [P.KB, P.TB, P.LB].forEach(m => { m.instanceColor.needsUpdate = true; P.G.add(m); });
    const vs = state.quality === 'light' ? [18, 12] : [36, 24];
    P.vesMesh = new THREE.Mesh(new THREE.SphereGeometry(250, vs[0], vs[1]),
      new THREE.MeshStandardMaterial({ color: KN_COL.vesicle, transparent: true, opacity: .28, roughness: .3, depthWrite: false, side: THREE.DoubleSide }));
    P.vesMesh.renderOrder = 3; P.G.add(P.vesMesh);
    P.latKey = null;
  },
  onQuality(P) { this.build(P); applyProc(); },
  strip(P) {
    const rows = [['KIF5B heavy chain', 'H1', KN.headSeq, 963, 'motor head, PDB 4HNA'], ['KLC light chain', 'L1', KN.tprSeq, 573, 'cargo hook (TPR), PDB 3ZFW · KLC2, a sister gene'],
      ['TUBA1A α-tubulin', 'TA', KN.aSeq, 451, 'PDB 4HNA · sheep, nearly identical to ours'], ['TUBB β-tubulin', 'TB', KN.bSeq, 444, 'PDB 4HNA']];
    let h = '<div class="mstrip kstrip">';
    rows.forEach(([name, k, seq, len, note]) => {
      h += `<div class="mrow"><span class="lbl" style="width:220px">${name} · ${len} aa</span><span class="kseq" data-k="${k}"><b></b><span class="rest">${seq}</span></span><span class="lbl r" style="width:auto;padding-left:10px">${seq.length} measured · ${note}</span></div>`;
    });
    stripEl.innerHTML = h + '</div>';
    P.stripShown = {};
  },
  apply(P, p) {
    P.p = p;
    const showSeq = (k, frac) => {
      const ch = P.chains.find(c => c.k === k), el = stripEl.querySelector(`.kseq[data-k="${k}"]`); if (!el) return;
      const seq = k === 'H1' ? KN.headSeq : k === 'L1' ? KN.tprSeq : k === 'TA' ? KN.aSeq : KN.bSeq;
      // the measured part of each chain is where translation of the shown letters happens
      const start = ch.parts[0][0] === 'lcoil0' ? KN_LCOIL / ch.n : 0, span = seq.length / ch.n;
      const n = Math.round(clamp((frac - start) / span) * seq.length);
      if (P.stripShown[k] === n) return; P.stripShown[k] = n;
      el.firstChild.textContent = seq.slice(0, n); el.lastChild.textContent = seq.slice(n);
    };
    // genes and mRNA
    const chromOn = p < .4, chromA = 1 - smooth(.33, .4, p);
    P.chrom.forEach((c, gi) => {
      c.g.visible = chromOn; c.mat.opacity = chromA;
      const lit = smooth(.02 + gi * .02, .06 + gi * .02, p);
      c.band.scale.set(1 + .25 * lit, 1, 1 + .25 * lit); c.bandMat.emissiveIntensity = .2 + lit * (.6 + .3 * Math.sin(p * 220));
    });
    P.mrna.forEach(m => { const f = smooth(m.t0, m.t0 + .06, p); m.mesh.visible = f > 0 && p < .44; m.mesh.geometry.setDrawRange(0, Math.floor(m.mesh.userData.total * f / 3) * 3); });
    const rOn = smooth(.17, .2, p) * (1 - smooth(.4, .44, p));
    P.ribos.forEach(r => { r.g.visible = rOn > .01; r.g.scale.setScalar(Math.max(.01, rOn)); });
    // translation progress per chain
    P.chains.forEach(ch => { ch.made = Math.round(ch.n * clamp((p - ch.t[0]) / (ch.t[1] - ch.t[0]))); });
    ['H1', 'L1', 'TA', 'TB'].forEach(k => { const ch = P.chains.find(c => c.k === k); showSeq(k, ch.made / ch.n); });
    // ---- poses ----
    const asm = ease((p - .5) / .12), land = ease((p - .63) / .07);
    const w = clamp((p - .7) / .22) * KN_STEPS;                       // walking: 0..KN_STEPS steps
    const siteM = (out, s) => knDimer(out, s, 0);
    const freeM = (out, k) => out.makeTranslation(P.fold[k].x, P.fold[k].y, P.fold[k].z);
    // heads: fold pose -> kinesin in solution (above the track) -> landed -> walking
    const headPose = (out, who) => {
      const fk = who === 'A' ? 'H1' : 'H2';
      freeM(knM[0], fk).multiply(knM[1].makeTranslation(-KN.headC.x, -KN.headC.y, -KN.headC.z));
      if (p < .5) return out.copy(knM[0]);
      // which site this head holds after the steps taken so far, and its swing if it is stepping now
      const k = Math.min(KN_STEPS - 1, Math.floor(w)), f = w - k, mover = k % 2 === 0 ? 'A' : 'B';
      const done = n => who === 'A' ? Math.ceil(n / 2) : Math.floor(n / 2);   // completed moves by this head
      let site = (who === 'A' ? KN_S0 : KN_S0 + 1) + 2 * done(p >= .7 ? k : 0);
      siteM(knM[2], site);
      if (p >= .7 && who === mover) {
        const sf = smooth(.4, .85, f);
        siteM(knM[3], site + 2); blendMatrix(knM[2], knM[2], knM[3], sf);
        const arc = Math.sin(Math.PI * sf), side = (Math.floor(w) % 4 < 2 ? 1 : -1);
        knM[3].makeTranslation(0, 48 * arc, 30 * side * arc); knM[2].premultiply(knM[3]);
        if (w >= KN_STEPS) siteM(knM[2], site + 2);
      }
      knM[3].makeTranslation(0, KN_LIFT * (1 - land), 0); knM[2].premultiply(knM[3]);
      return blendMatrix(out, knM[0], knM[2], asm);
    };
    const HA = headPose(new THREE.Matrix4(), 'A'), HB = headPose(new THREE.Matrix4(), 'B');
    const neck = (m, out) => out.copy(KN.head[KN.head.length - 1]).applyMatrix4(m);
    const nA = neck(HA, new THREE.Vector3()), nB = neck(HB, new THREE.Vector3());
    const J = P.J = nA.clone().add(nB).multiplyScalar(.5).add(V3(0, 34, 0));
    const xcm = (KN_S0 + .5 - (KN_L - 1) / 2) * KN_DIMER - 6 * KN_HELIX + KN_DIMER * w;
    const C = P.C = V3(lerp(J.x, xcm - 40, clamp((p - .62) / .1)), J.y + KN_STALK - 20, 0);
    // stalk / light-chain frame: from J toward C (assembled) or lying along +x beside each head (folding)
    const frame = (out, base, top, offZ) => {
      const dir = knV[0].subVectors(top, base), len = dir.length(); dir.normalize();
      knQ[0].setFromUnitVectors(UP, dir); out.compose(base, knQ[0], knV[1].set(1, len / KN_STALK, 1));
      if (offZ) out.premultiply(knM[3].makeTranslation(0, 0, offZ));
      return out;
    };
    const stalkM = s => {
      const fk = s ? 'H2' : 'H1';
      const fb = V3(P.fold[fk].x + 60, P.fold[fk].y, 0), ft = fb.clone().add(V3(KN_STALK, 0, 0));
      const base = fb.clone().lerp(J, asm), d0 = V3(1, 0, 0), d1 = V3().subVectors(C, J).normalize();
      knQ[0].setFromUnitVectors(UP, d0); knQ[1].setFromUnitVectors(UP, d1); knQ[0].slerp(knQ[1], asm);
      const len = lerp(KN_STALK, C.distanceTo(J), asm);
      const top = V3(0, len, 0).applyQuaternion(knQ[0]).add(base);
      return frame(new THREE.Matrix4(), base, top, (s ? 1 : -1) * 36 * (1 - asm));
    };
    const SM = [stalkM(0), stalkM(1)];
    const lcoilM = s => {
      const fk = s ? 'L2' : 'L1', fb = V3(P.fold[fk].x - 580, P.fold[fk].y + (s ? -60 : 60), 0);
      const solo = frame(new THREE.Matrix4(), fb, fb.clone().add(V3(KN_STALK, 0, 0)), 0);
      return blendMatrix(new THREE.Matrix4(), solo, frame(new THREE.Matrix4(), J, C, 0), asm);
    };
    const LM = [lcoilM(0), lcoilM(1)];
    const tprM = s => {
      const fk = s ? 'L2' : 'L1';
      const solo = freeM(new THREE.Matrix4(), fk).multiply(knM[1].makeTranslation(-KN.tprC.x, -KN.tprC.y, -KN.tprC.z));
      const dir = knV[2].subVectors(C, J).normalize(), side = knV[3].set(0, 0, 1);
      const pos = C.clone().addScaledVector(dir, -24).addScaledVector(side, s ? 40 : -40);
      const on = new THREE.Matrix4().makeBasis(knV[4].copy(dir).cross(side).normalize(), dir.clone(), side.clone()).setPosition(pos)
        .multiply(knM[1].makeTranslation(-KN.tprC.x, -KN.tprC.y, -KN.tprC.z));
      return blendMatrix(new THREE.Matrix4(), solo, on, asm);
    };
    const TM = [tprM(0), tprM(1)];
    const domM = { headA: HA, headB: HB, stalk0: SM[0], stalk1: SM[1], lcoil0: LM[0], lcoil1: LM[1], tprA: TM[0], tprB: TM[1] };
    // tubulin pair: fold separately -> pair up -> fly into the plus end of the track
    const pairAt = ease((p - .5) / .06), fly = ease((p - .56) / .07);
    const tubM = k => {
      const own = k === 'alpha' ? 'TA' : 'TB';
      const solo = freeM(new THREE.Matrix4(), own).multiply(knM[1].makeTranslation(-(k === 'alpha' ? KN.aC : KN.bC).x, -(k === 'alpha' ? KN.aC : KN.bC).y, -(k === 'alpha' ? KN.aC : KN.bC).z));
      const mid = V3(-1040, 110, 0), pair = new THREE.Matrix4().makeTranslation(mid.x, mid.y, mid.z);
      const m = blendMatrix(new THREE.Matrix4(), solo, pair, pairAt);
      return blendMatrix(m, m, knDimer(new THREE.Matrix4(), KN_L - 1, 0), fly);
    };
    domM.alpha = tubM('alpha'); domM.beta = tubM('beta');
    // place beads: extruded coil while being made -> folded into its domain
    const place = (mesh, list) => {
      list.forEach((b, i) => {
        const ch = b.ch;
        if (b.i >= ch.made) { mesh.setMatrixAt(i, ZERO); return; }
        const coil = ch.U[ch.made - 1 - b.i];
        const fs = .38 + .07 * b.i / ch.n, f = smooth(fs, fs + .07, p);
        knV[0].copy(b.L).applyMatrix4(domM[b.dom]);
        knV[0].lerp(coil, 1 - f);
        _m.compose(knV[0], _q.identity(), _s.set(3, 3, 3));
        mesh.setMatrixAt(i, _m);
      });
      mesh.instanceMatrix.needsUpdate = true;
    };
    place(P.KB, P.beads.kin); place(P.TB, P.beads.tub);
    // microtubule lattice grows toward the plus end; the pair we just made is the last one in
    const key = Math.round(clamp((p - .5) / .14) * 400);
    if (key !== P.latKey) {
      P.latKey = key;
      const a = P.lat.a, b = P.lat.b; let n = 0;
      for (let i = 0; i < KN_L; i++) for (let j = 0; j < KN_PF; j++) {
        const t0 = (i + j / KN_PF) / KN_L * .86, e = ease(clamp((key / 400 - t0) / .12));
        const skip = i === KN_L - 1 && j === 0;
        knDimer(knM[0], i, j);
        knM[1].makeTranslation(60 * (1 - e), 140 * (1 - e), 0); knM[0].multiply(knM[1]);
        [[a, 0], [b, 1]].forEach(([s]) => s.c.forEach((c0, q) => {
          if (e <= 0 || skip) { P.LB.setMatrixAt(n++, ZERO); return; }
          knV[0].copy(c0).applyMatrix4(knM[0]); const r = s.r[q] * e;
          _m.compose(knV[0], _q.identity(), _s.set(r, r, r)); P.LB.setMatrixAt(n++, _m);
        }));
      }
      P.LB.instanceMatrix.needsUpdate = true;
    }
    // cargo vesicle drops onto the light chains, then rides along
    const vin = ease((p - .6) / .05), dirJC = knV[5].subVectors(C, J).normalize();
    P.vesC = C.clone().addScaledVector(dirJC, 270 + 900 * (1 - vin));
    P.vesMesh.visible = p > .6; P.vesMesh.position.copy(P.vesC);
    // ATP: the front (bound) head takes an ATP early in each step cycle
    P.atp = null;
    if (p >= .7 && w < KN_STEPS) {
      const k = Math.floor(w), f = w - k, front = k % 2 === 0 ? HB : HA;
      if (f > .08 && f < .55) P.atp = neck(front, new THREE.Vector3()).add(V3(-18, 34, 0));
    }
    // camera: genes -> ribosomes -> folding -> assembly -> heads close up -> zoom out
    const F = [
      [0, V3(-2270, 560, 0), 620], [.13, V3(-1900, 650, 0), 900], [.22, V3(-1400, 650, 0), 900], [.38, V3(-750, 650, 0), 1000],
      [.5, V3(-450, 650, 0), 1150], [.63, V3(xcm, 520, 0), 760], [.72, V3(xcm, 165, 0), 175], [.88, V3(xcm, 165, 0), 175], [.95, V3(xcm, 620, 0), 1000],
    ];
    let a = F[0], b = F[0];
    for (let i = 0; i < F.length; i++) if (p >= F[i][0]) { a = F[i]; b = F[i + 1] || F[i]; }
    const dur = b === a ? 1 : Math.min(.05, b[0] - a[0]), tt = b === a ? 0 : ease((p - (b[0] - dur)) / dur);
    P.focus = { c: a[1].clone().lerp(b[1], tt), r: lerp(a[2], b[2], tt) };
  },
};

