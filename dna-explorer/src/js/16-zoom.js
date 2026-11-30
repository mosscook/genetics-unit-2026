// Zoom ladder: base pair -> nucleosome -> chromatin chain -> loops -> chromosome territory -> nucleus ---------
// Everything shares one world in angstroms and nests at the origin, so zooming is just the camera pulling back.
// Measured: the DNA path and histones of 1KX5. Sizes from the literature; arrangements beyond the nucleosome are
// generated to match them (see the Lesson 2 box), not measured.
const ZM_ST = [
  { name: 'Base pairs', size: '2 nm', r: 26 },
  { name: 'Nucleosome', size: '11 nm', r: 105 },
  { name: 'Chromatin chain', size: '100 nm', r: 560 },
  { name: 'Loops', size: '1 µm', r: 4600 },
  { name: 'Chromosome territory', size: '3 µm', r: 15000 },
  { name: 'Nucleus', size: '6 µm', r: 41000 },
];
const ZM_Z = new THREE.Vector3(0, 0, 1);
const ZM_DW = .07, ZM_TR = (1 - ZM_ST.length * ZM_DW) / (ZM_ST.length - 1);
const zmP = s => s * (ZM_DW + ZM_TR);                        // where each station's dwell starts
// GRCh38 chromosome lengths, Mb (X twice: this nucleus is XX, 23 pairs)
const ZM_MB = [248.9, 242.2, 198.3, 190.2, 181.5, 170.8, 159.3, 145.1, 138.4, 133.8, 135.1, 133.3, 114.4, 107.0, 102.0, 90.3, 83.3, 80.4, 58.6, 64.4, 46.7, 50.8, 156.0];
const ZM_COL = { hist: 0x9fb4d8, dna: 0xffd166, coh: 0xff6fb8, chr11: 0x4a8cff, env: 0xc9b8e8, pore: 0x8f7fc0, nucleolus: 0x8d7aa8 };
function zmRand(seed) { let x = seed * 9301 + 49297; return () => { x = (x * 9301 + 49297) % 233280; return x / 233280; }; }
function zmToon(color, vc) {
  return new THREE.MeshToonMaterial({ color: vc ? 0xffffff : color, vertexColors: !!vc, transparent: true, opacity: 0 });
}
function zmFade(mat, op) { mat.opacity = op; mat.transparent = op < .999; mat.depthWrite = op > .5; }
const zmWin = (r, a, b) => smooth(Math.log(a), Math.log(b), Math.log(r));   // 0 below a, 1 above b (log scale)
function zmKmeans(pts, k, iters) {
  const C = pts.filter((_, i) => i % Math.floor(pts.length / k) === 0).slice(0, k).map(p => p.clone());
  const lab = new Int32Array(pts.length);
  for (let it = 0; it < iters; it++) {
    pts.forEach((p, i) => { let b = 0, bd = 1e18; C.forEach((c, j) => { const d = p.distanceToSquared(c); if (d < bd) { bd = d; b = j; } }); lab[i] = b; });
    const S = C.map(() => [new THREE.Vector3(), 0]);
    pts.forEach((p, i) => { S[lab[i]][0].add(p); S[lab[i]][1]++; });
    S.forEach(([s, n], j) => { if (n) C[j].copy(s).multiplyScalar(1 / n); });
  }
  const R = C.map(() => [0, 0]);
  pts.forEach((p, i) => { R[lab[i]][0] += p.distanceToSquared(C[lab[i]]); R[lab[i]][1]++; });
  return C.map((c, j) => ({ c, r: Math.sqrt(R[j][0] / Math.max(1, R[j][1])) + 4 }));
}
function zmBuild(P, D) {
  const F = D.frameM, nF = F.length, rnd = zmRand(7);
  const lq = state.quality === 'light';
  // --- one coarse nucleosome: histone blobs + its DNA superhelix, as a single geometry ------------------
  const ca = [];
  D.res.forEach((r, ri) => { if (D.chains[r.ci].kind !== 'p') return; const a = findAtom(D, ri, 'CA'); if (a >= 0) ca.push(apos(D, a, new THREE.Vector3())); });
  const blobs = zmKmeans(ca, 28, 8), acc = new Acc(), sph = new THREE.SphereGeometry(1, lq ? 8 : 12, lq ? 6 : 9);
  blobs.forEach(b => acc.add(sph, sphM(b.c, b.r), ZM_COL.hist));
  const path = new THREE.CatmullRomCurve3(F.map(m => new THREE.Vector3().setFromMatrixPosition(m)));
  acc.add(new THREE.TubeGeometry(path, nF * 2, 10, lq ? 5 : 8, false), new THREE.Matrix4(), ZM_COL.dna);
  const nucGeo = acc.build();
  // --- chain: walk out both ways from the real nucleosome, linker DNA with random bends, kept compact ---
  const F0 = F[0], FL = F[nF - 1], iF0 = F0.clone().invert(), iFL = FL.clone().invert();
  const linker = (L, phi, th) => {
    const ax = new THREE.Vector3(Math.cos(phi), Math.sin(phi), 0), m = new THREE.Matrix4().makeRotationAxis(ax, th / 2);
    return m.multiply(new THREE.Matrix4().makeTranslation(0, 0, L * RISE)).multiply(new THREE.Matrix4().makeRotationZ(L * TW))
      .multiply(new THREE.Matrix4().makeRotationAxis(ax, th / 2));
  };
  const cOf = T => new THREE.Vector3().setFromMatrixPosition(T);
  const nuc = [{ T: new THREE.Matrix4(), c: new THREE.Vector3() }];
  const links = [];
  const grow = dirn => {
    let cur = nuc[0];
    for (let n = 0; n < 20; n++) {
      let best = null;
      const cen = nuc.reduce((s, q) => s.add(q.c), new THREE.Vector3()).multiplyScalar(1 / nuc.length);
      for (let tries = 0; tries < 14; tries++) {
        const L = 18 + Math.floor(rnd() * 32), lk = linker(L, rnd() * Math.PI * 2, rnd() * 1.4);
        let T, a, b;
        if (dirn > 0) { a = cur.T.clone().multiply(FL); const ent = a.clone().multiply(lk); T = ent.clone().multiply(iF0); b = ent; }
        else { b = cur.T.clone().multiply(F0); const ex = b.clone().multiply(lk.clone().invert()); T = ex.clone().multiply(iFL); a = ex; }
        const c = cOf(T);
        if (nuc.some(q => q.c.distanceTo(c) < 104)) continue;
        const score = Math.abs(c.distanceTo(cen) - 170) + rnd() * 260;
        if (!best || score < best.score) best = { T, c, a, b, score };
      }
      if (!best) break;
      const q = { T: best.T, c: best.c };
      dirn > 0 ? nuc.push(q) : nuc.unshift(q);
      links.push([best.a, best.b]);
      cur = q;
    }
  };
  grow(1); grow(-1);
  const linkAcc = new Acc();
  links.forEach(([a, b]) => {
    const pa = cOf(a), pb = cOf(b), za = new THREE.Vector3().setFromMatrixColumn(a, 2), zb = new THREE.Vector3().setFromMatrixColumn(b, 2);
    const d = pa.distanceTo(pb), cv = new THREE.CubicBezierCurve3(pa, pa.clone().addScaledVector(za, d * .4), pb.clone().addScaledVector(zb, -d * .4), pb);
    linkAcc.add(new THREE.TubeGeometry(cv, 16, 10, lq ? 5 : 8, false), new THREE.Matrix4(), ZM_COL.dna);
  });
  P.chainMat = zmToon(0, true);
  P.linkMid = links.length ? cOf(links[0][0]).lerp(cOf(links[0][1]), .5) : new THREE.Vector3();
  P.chain = new THREE.InstancedMesh(nucGeo, P.chainMat, nuc.length); P.chain.frustumCulled = false;
  nuc.forEach((q, i) => P.chain.setMatrixAt(i, q.T));
  P.chainLinks = new THREE.Mesh(linkAcc.build(), P.chainMat);
  P.G.add(P.chain, P.chainLinks);
  const chainC = nuc.reduce((s, q) => s.add(q.c), new THREE.Vector3()).multiplyScalar(1 / nuc.length);
  const chainDir = nuc[nuc.length - 1].c.clone().sub(nuc[0].c).normalize();
  P.cen = [P.bpC, new THREE.Vector3(), chainC];
  P.nNuc = nuc.length;
  // --- loops: the chain as a 24 nm-thick tube, gathered into loops held by cohesin rings ---------------
  const K = 12, pts = [], anchors = [];
  for (let j = 0; j < K; j++) {
    const a = new THREE.Vector3((j - K / 2) * 650, 0, 0), ang = rnd() * Math.PI * 2;
    const out = new THREE.Vector3(.25 * (rnd() - .5), Math.cos(ang), Math.sin(ang)).normalize();
    const side = new THREE.Vector3(1, 0, 0).cross(out).normalize(), R = 900 + rnd() * 1500, ph = [rnd() * 6, rnd() * 6, rnd() * 6];
    anchors.push({ a, out });
    for (let t = 0; t < 1; t += 1 / 46) {
      const w = Math.sin(Math.PI * t);
      pts.push(a.clone().addScaledVector(out, R * (1 - Math.cos(2 * Math.PI * t)) / 2 * 1.6)
        .addScaledVector(side, Math.sin(2 * Math.PI * t) * R * .55)
        .add(new THREE.Vector3(Math.sin(t * 17 + ph[0]), Math.sin(t * 13 + ph[1]), Math.sin(t * 19 + ph[2])).multiplyScalar(170 * w)));
    }
  }
  const m0 = Math.floor(6.35 * 46), tan = pts[m0 + 1].clone().sub(pts[m0 - 1]).normalize();
  const rot = new THREE.Quaternion().setFromUnitVectors(tan, chainDir), off = chainC.clone().sub(pts[m0].clone().applyQuaternion(rot));
  const place = v => v.applyQuaternion(rot).add(off);
  pts.forEach(place);
  P.loopsMat = zmToon(ZM_COL.dna);
  P.loops = new THREE.Mesh(new THREE.TubeGeometry(new THREE.CatmullRomCurve3(pts), pts.length * 3, 115, lq ? 6 : 10, false), P.loopsMat);
  P.cohMat = zmToon(ZM_COL.coh);
  const ringAcc = new Acc(), tor = new THREE.TorusGeometry(230, 34, 8, 24);
  anchors.forEach(({ a, out }) => {
    const pa = place(a.clone().addScaledVector(out, 260)), n = out.clone().applyQuaternion(rot);
    ringAcc.add(tor, new THREE.Matrix4().compose(pa, new THREE.Quaternion().setFromUnitVectors(new THREE.Vector3(0, 0, 1), n), new THREE.Vector3(1, 1, 1)), ZM_COL.coh);
  });
  P.rings = new THREE.Mesh(ringAcc.build(), new THREE.MeshToonMaterial({ vertexColors: true, transparent: true, opacity: 0 }));
  P.G.add(P.loops, P.rings);
  const loopsC = pts.reduce((s, v) => s.add(v), new THREE.Vector3()).multiplyScalar(1 / pts.length);
  P.ringAt = place(anchors[6].a.clone()).clone();
  P.cen.push(loopsC);
  // --- territory of chromosome 11: lumpy domains, one of them the loops we just saw --------------------
  const rT = 1251 * Math.cbrt(135.1) * 1.25, terrC = loopsC.clone().add(new THREE.Vector3(.4, .6, -.7).normalize().multiplyScalar(rT * .55));
  const blobGeo = new THREE.SphereGeometry(1, lq ? 10 : 16, lq ? 8 : 12);
  const terr = (center, radius, n, col, seed) => {
    const r2 = zmRand(seed), out = [];
    for (let i = 0; i < n; i++) {
      const v = new THREE.Vector3(r2() - .5, r2() - .5, r2() - .5).multiplyScalar(2);
      if (v.length() > 1) { i--; continue; }
      out.push({ c: center.clone().addScaledVector(v, radius * .78), r: radius * (.2 + r2() * .16), col });
    }
    return out;
  };
  const t11 = terr(terrC, rT, 44, ZM_COL.chr11, 11);
  t11.push({ c: loopsC.clone(), r: 2600, col: ZM_COL.chr11 });
  const inst = (list, mat) => {
    const m = new THREE.InstancedMesh(blobGeo, mat, list.length); m.frustumCulled = false;
    const c = new THREE.Color(), hsl = {};
    list.forEach((b, i) => {
      m.setMatrixAt(i, sphM(b.c, b.r));
      c.setHex(b.col).getHSL(hsl); c.setHSL(hsl.h, hsl.s, clamp(hsl.l + (((i * 37) % 11) / 11 - .5) * .14)); m.setColorAt(i, c);
    });
    m.instanceColor.needsUpdate = true; return m;
  };
  P.terrMat = new THREE.MeshToonMaterial({ transparent: true, opacity: 0 });
  P.terr = inst(t11, P.terrMat); P.G.add(P.terr);
  P.cen.push(terrC);
  // --- nucleus: 46 territories (23 pairs), nucleolus, envelope with pores --------------------------------
  const RN = 30000, nucC = terrC.clone().add(new THREE.Vector3(-.5, -.3, -.6).normalize().multiplyScalar(13000));
  const placed = [{ c: terrC, r: rT }], others = [];
  const nucleolus = nucC.clone().add(new THREE.Vector3(.2, -.7, .5).normalize().multiplyScalar(9000));
  placed.push({ c: nucleolus, r: 6500 });
  const hueOf = i => { const h = (i * .137) % 1; return h > .5 && h < .7 ? h - .2 : h; };   // keep blue for chromosome 11
  const rn = zmRand(23);
  ZM_MB.forEach((mb, ci) => [0, 1].forEach(copy => {
    if (ci === 10 && copy === 0) return;                       // this copy of chromosome 11 is the one we zoomed out of
    const r = 1251 * Math.cbrt(mb) * 1.25;
    let c = null;
    for (let tries = 0; tries < 400 && !c; tries++) {
      const v = new THREE.Vector3(rn() - .5, rn() - .5, rn() - .5).multiplyScalar(2);
      if (v.length() > 1) continue;
      const cand = nucC.clone().addScaledVector(v, RN - r * .85);
      const slack = tries > 250 ? .45 : .75;
      if (placed.every(q => q.c.distanceTo(cand) > (q.r + r) * slack)) c = cand;
    }
    if (!c) return;
    placed.push({ c, r });
    const col = ci === 10 ? ZM_COL.chr11 : new THREE.Color().setHSL(hueOf(ci), .2, .7).getHex();
    terr(c, r, ci === 10 ? 44 : 14, col, 100 + ci * 2 + copy).forEach(b => others.push(b));
    if (ci === 10) P.chr11b = c;
  }));
  const nl = terr(nucleolus, 6000, 10, ZM_COL.nucleolus, 5);
  P.nucMat = new THREE.MeshToonMaterial({ transparent: true, opacity: 0 });
  P.nucTerr = inst(others.concat(nl), P.nucMat); P.G.add(P.nucTerr);
  P.nucleolusAt = nucleolus;
  P.envMat = new THREE.MeshToonMaterial({ color: ZM_COL.env, side: THREE.BackSide, transparent: true, opacity: 0 });
  P.env = new THREE.Mesh(new THREE.SphereGeometry(RN, lq ? 40 : 72, lq ? 30 : 54), P.envMat);
  P.env.position.copy(nucC); P.G.add(P.env);
  const nPore = lq ? 600 : 1130;                                  // ~10 pores per square micrometre
  P.poreMat = new THREE.MeshToonMaterial({ color: ZM_COL.pore, transparent: true, opacity: 0 });
  P.pores = new THREE.InstancedMesh(new THREE.TorusGeometry(420, 180, 6, lq ? 12 : 18), P.poreMat, nPore); P.pores.frustumCulled = false;
  P.poreN = [];
  for (let i = 0; i < nPore; i++) {                               // even spread over the sphere (golden spiral)
    const y = 1 - 2 * (i + .5) / nPore, rr = Math.sqrt(1 - y * y), th = i * 2.39996;
    P.poreN.push(new THREE.Vector3(Math.cos(th) * rr, y, Math.sin(th) * rr));
  }
  P.G.add(P.pores);
  P.nucC = nucC; P.RN = RN;
  P.cen.push(nucC);
  P.ready = true;
}
PROCS.zoom = {
  title: 'Zoom out: DNA to nucleus', duration: 84, scheme: 'base', style: 'ball',
  label: () => 'Zoom ladder · to scale',
  setup(P) {
    let seq = ''; while (seq.length < 147) seq += state.seq;
    buildIdeal(seq.slice(0, 147));
    P.G = new THREE.Group(); root.add(P.G);
    P.camDirect = true;
    P.was = { near: camera.near, far: camera.far, zoom: controls.enableZoom, maxD: controls.maxDistance };
    controls.enableZoom = false; controls.maxDistance = Infinity;
    P.bpC = new THREE.Vector3(0, 0, 60);
    P.prot = { oct: protein('Histone octamer', ZM_COL.hist, shapes.octamer, V3(0, 0, 30), '1KX5', { labelReal: V3(0, 0, 48) }) };
    P.proteins = [P.prot.oct, { group: P.G, frame: false, dispose: () => {
      root.remove(P.G); disposeTree(P.G);
      camera.near = P.was.near; camera.far = P.was.far; camera.updateProjectionMatrix();
      controls.enableZoom = P.was.zoom; controls.maxDistance = P.was.maxD; $('scaleBar').hidden = true;
      Object.values(meshes).forEach(o => o.mesh.visible = true); [linkMesh, hbMesh].forEach(m => m && (m.visible = true));
    } }];
    loadProtein('1KX5').then(D => {
      if (state.proc !== P || !D.frameM) return;
      // start on the base pair that faces the camera, on the outside of the wrap
      let best = 0; D.frameM.forEach((m, i) => { if (m.elements[14] > D.frameM[best].elements[14]) best = i; });
      P.bpC = new THREE.Vector3().setFromMatrixPosition(D.frameM[best]);
      P.D = D; zmBuild(P, D); applyProc();
    }).catch(() => {});
    const tag = (txt, col, fn) => addTag(txt, 'protein', out => P.ready ? fn(out) : null, col);
    const R = () => P.r || 26;
    tag('Linker DNA', hex(ZM_COL.dna), out => R() > 250 && R() < 1400 ? out.copy(P.linkMid) : null);
    tag('Cohesin ring', hex(ZM_COL.coh), out => R() > 2200 && R() < 9000 ? out.copy(P.ringAt) : null);
    tag('Chromosome 11', hex(ZM_COL.chr11), out => R() > 8000 && R() < 26000 ? out.copy(P.cen[4]).add(V3(0, 9000, 0)) : null);
    tag('Nucleolus', hex(ZM_COL.nucleolus), out => R() > 24000 ? out.copy(P.nucleolusAt) : null);
    tag('Chromosome 11, other copy', hex(ZM_COL.chr11), out => R() > 24000 && P.chr11b ? out.copy(P.chr11b) : null);
    tag('Nuclear envelope with pores', hex(ZM_COL.pore), out => R() > 24000 ? out.copy(P.nucC).add(V3(0, P.RN * .92, 0)) : null);
    P.steps = ZM_ST.map((s, i) => [zmP(i), [
      'Zoom out from DNA to a whole nucleus, every step to scale. Start with base pairs: DNA is 2 nm wide, tens of thousands of times thinner than a hair.',
      'About every 200 base pairs, DNA wraps 1.7 times around eight histone proteins. This spool is a nucleosome, 11 nm across: real structure, PDB 1KX5.',
      'Nucleosomes strung on linker DNA make a chain 5 to 24 nm thick that folds back on itself. Textbooks often show a neat 30 nm coil, but 3D imaging inside cells finds a looser, irregular chain like this.',
      'The chain gathers into loops, each tens to hundreds of thousands of base pairs long. Ring-shaped proteins called cohesin hold the base of many loops.',
      'Loops crowd together into a chromosome territory. This is chromosome 11: about 135 million base pairs, including the hemoglobin gene HBB.',
      'The nucleus, about 6 µm across, holds 46 chromosomes, each in its own territory. Both copies of chromosome 11 are blue: one from each parent. Stretched end to end, its DNA would reach about 2 meters.',
    ][i]]);
  },
  strip(P) {
    stripEl.innerHTML = `<div class="ladder" role="group" aria-label="Zoom levels">${ZM_ST.map((s, i) =>
      `<button type="button" class="lad" data-s="${i}"><b>${s.size}</b><span>${s.name}</span></button>`).join('<i class="ladsep" aria-hidden="true">›</i>')}
      <button type="button" class="lad side" data-go="kinesin"><b>~80 nm</b><span>Also this size: kinesin ▸</span></button></div>`;
    stripEl.querySelectorAll('.lad[data-s]').forEach(b => b.addEventListener('click', () => {
      const Pp = state.proc; if (!Pp) return; Pp.p = zmP(+b.dataset.s) + ZM_DW * .5; Pp.playing = false; updatePlayBtn(); applyProc();
    }));
    stripEl.querySelector('[data-go]').addEventListener('click', () => startProc('kinesin'));
  },
  apply(P, p) {
    // zoom level: hold at each station, glide between them on a log scale
    let s = Math.min(ZM_ST.length - 1, Math.floor(p / (ZM_DW + ZM_TR))), r = ZM_ST[s].r, u = 0;
    const t = (p - zmP(s) - ZM_DW) / ZM_TR;
    if (t > 0 && s < ZM_ST.length - 1) {
      r = Math.exp(lerp(Math.log(ZM_ST[s].r), Math.log(ZM_ST[s + 1].r), ease(t)));
      u = (r - ZM_ST[s].r) / (ZM_ST[s + 1].r - ZM_ST[s].r);
    }
    P.r = r;
    const cen = P.ready ? P.cen : [P.bpC, V3(0, 0, 0)];
    const ca = cen[Math.min(s, cen.length - 1)], cb = cen[Math.min(s + 1, cen.length - 1)];
    P.focus = { c: ca.clone().lerp(cb, u), r };
    let cur = 0; ZM_ST.forEach((st, i) => { if (Math.abs(Math.log(r / st.r)) < Math.abs(Math.log(r / ZM_ST[cur].r))) cur = i; });
    stripEl.querySelectorAll('.lad[data-s]').forEach(b => b.classList.toggle('on', +b.dataset.s === cur));
    // the real atoms: DNA on 1KX5's measured path, real histones
    const D = P.D, atomic = r < 330;
    if (D) for (let k = 0; k < M.N; k++) { const fr = D.frameM[k] || D.frameM[D.frameM.length - 1]; setNuc(M.S1[k], fr); setNuc(M.S2[k], fr); M.S1[k].pair.on = true; }
    else layoutStraight();
    Object.values(meshes).forEach(o => o.mesh.visible = atomic); [linkMesh, hbMesh].forEach(m => m && (m.visible = atomic && state.hb));
    const g = P.prot.oct; g.show(atomic && r > 34);
    setPose(g, V3(0, 0, 0), V3(1, 0, 0), V3(0, 1, 0));
    if (!P.ready) return;
    // coarse levels fade in as you pull back, and out once the next level takes over
    zmFade(P.chainMat, zmWin(r, 150, 330) * (1 - zmWin(r, 2600, 4400)));
    const lo = zmWin(r, 1500, 3200) * (1 - zmWin(r, 10000, 15000));
    zmFade(P.loopsMat, lo); P.rings.material.opacity = lo; P.rings.material.transparent = lo < .999; P.rings.material.depthWrite = lo > .5;
    zmFade(P.terrMat, zmWin(r, 8000, 13000) * (lo > .5 ? .55 : 1));
    const nu = zmWin(r, 17000, 34000);
    zmFade(P.nucMat, nu); zmFade(P.envMat, nu * .9); zmFade(P.poreMat, nu);
    [[P.chain, P.chainMat], [P.chainLinks, P.chainMat], [P.loops, P.loopsMat], [P.rings, P.rings.material], [P.terr, P.terrMat], [P.nucTerr, P.nucMat], [P.env, P.envMat], [P.pores, P.poreMat]]
      .forEach(([m, mat]) => { m.visible = mat.opacity > .01; });
  },
  frame(P) {
    // scale bar, and pores only on the far half of the envelope so the cut-away stays open
    const bar = $('scaleBar'), d = camera.position.distanceTo(controls.target);
    const perPx = 2 * d * Math.tan(camera.fov * Math.PI / 360) / view.clientHeight;     // angstroms per pixel at the focus
    const nice = [1, 2, 5]; let best = null;
    for (let e = 0; e < 7 && !best; e++) for (const n of nice) { const len = n * Math.pow(10, e) * 10; if (len / perPx >= 56) { best = [n * Math.pow(10, e), len / perPx]; break; } }
    if (best) { bar.hidden = false; const nm = best[0]; bar.firstChild.style.width = best[1].toFixed(0) + 'px'; bar.lastChild.textContent = nm >= 1000 ? `${nm / 1000} µm` : `${nm} nm`; }
    if (P.ready && P.pores.visible) {
      const cd = _v3.subVectors(camera.position, P.nucC).normalize();
      P.poreN.forEach((n, i) => {
        if (n.dot(cd) > -.05) { P.pores.setMatrixAt(i, ZERO); return; }
        _m.compose(knV[0].copy(n).multiplyScalar(P.RN).add(P.nucC), _q.setFromUnitVectors(ZM_Z, n), _s.set(1, 1, 1));
        P.pores.setMatrixAt(i, _m);
      });
      P.pores.instanceMatrix.needsUpdate = true;
    }
  },
};

