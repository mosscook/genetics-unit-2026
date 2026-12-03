// DNA damage ----------------------------------------------------------------
// Four short animations for Lesson 4, all on the GENETICS gene (protein MGENETICS), each a pure function of progress:
//   uv       sunlight welds a T and the C next to it (a pyrimidine dimer); repair cuts it out, or copying turns C into T
//   oxidize  X-rays split water; the hydroxyl radical turns a G into 8-oxo-G, which pairs with A; copying turns G into T
//   smoke    benzo[a]pyrene from smoke sticks to a G (an adduct); copying turns G into T
//   breaks   a single-strand break is sealed; a double-strand break is held by Ku, trimmed and joined, losing two letters
// The "copy" in uv/oxidize/smoke is two rounds of the same move: one old strand drifts away and a new partner strand
// flies in where it was. After round 2 the duplex is the new strands only, with the changed pair.
const DMG = {
  seq: PRESETS.gene,   // CGTAGAATTC ATG GGT GAA AAT GAA ACT ATT TGT TCT TAA GC -> MGENETICS
  gene: 10,            // index of the ATG
  uv: { k1: 34, k2: 35, patch: [28, 40] },   // T34 C35 on strand 1 (codon TCT, Ser); the C becomes T: TTT (Phe)
  oxidize: { k: 16 },  // G16: GAA (Glu) -> TAA (stop)
  smoke: { k: 13 },    // G13: GGT (Gly) -> TGT (Cys)
  breaks: { ss: 14, c1: 21, c2: 24, lost: 2 },   // nick after S1[14]; double-strand break: S1 cut after 21, S2 cut after 23, pairs 22-23 lost
};
const dseg = (p, a, b) => clamp((p - a) / (b - a));
const dmgMut = (k, b) => DMG.seq.slice(0, k) + b + DMG.seq.slice(k + 1);
function dmgProtein(seq) {
  let out = '';
  for (let i = DMG.gene; i + 2 < seq.length; i += 3) { const aa = aaOf(seq.slice(i, i + 3)); if (aa === '*') return { aa: out, stop: true }; out += aa; }
  return { aa: out, stop: false };
}
// local positions on the nucleotide templates (Å), used to hang marks on the right atom
function dmgLocal(key, name) { const d = DEFS[key]; return d.atoms[d.idx[name]].p.clone(); }
const DMG_LOC = (() => {
  const c8 = dmgLocal('dG', 'C8'), n7 = dmgLocal('dG', 'N7'), n9 = dmgLocal('dG', 'N9');
  const o8dir = c8.clone().sub(n7.clone().add(n9).multiplyScalar(.5)).normalize();
  const n2 = dmgLocal('dG', 'N2'), c2 = dmgLocal('dG', 'C2');
  const n2dir = n2.clone().sub(c2).normalize();
  return { o8: c8.clone().addScaledVector(o8dir, 1.23), o8far: c8.clone().addScaledVector(o8dir, 14), n2: n2.clone(), n2dir };
})();
// small scene objects that are not proteins (light, radicals, molecules); they never steer the camera
function fxObj(build) {
  const group = new THREE.Group(); group.visible = false; root.add(group); build(group);
  const pg = { name: '', group, want: false, frame: false };
  pg.show = on => { pg.want = on; group.visible = on; };
  pg.dispose = () => { root.remove(group); group.traverse(x => { if (x.geometry) x.geometry.dispose(); if (x.material) x.material.dispose(); }); };
  return pg;
}
const fxMat = (color, opacity = 1) => new THREE.MeshBasicMaterial({ color, transparent: opacity < 1, opacity, depthWrite: opacity >= 1 });
const FX = {
  photon(g) {   // a short wave packet travelling along +y of the group, head at the origin
    const pts = []; for (let i = 0; i <= 120; i++) { const t = i / 120, y = -46 + 46 * t, env = Math.sin(Math.PI * t); pts.push(new THREE.Vector3(Math.sin(t * Math.PI * 10) * 2.6 * env, y, 0)); }
    g.add(new THREE.Mesh(new THREE.TubeGeometry(new THREE.CatmullRomCurve3(pts), 160, .38, 6), fxMat(0xc49bff)));
  },
  streak(g) {   // an X-ray track along +y, head at the origin
    const m = new THREE.Mesh(new THREE.CylinderGeometry(.28, .28, 90, 6, 1, true), fxMat(0xdbe7ff, .85)); m.position.y = -45; g.add(m);
    const h = new THREE.Mesh(new THREE.SphereGeometry(1.1, 12, 8), fxMat(0xffffff)); g.add(h);
  },
  oh(g) {       // hydroxyl radical: an oxygen with one hydrogen, plus a halo for the unpaired electron
    const o = new THREE.Mesh(new THREE.SphereGeometry(1.5, 16, 12), fxMat(0xff4d4d)); g.add(o);
    const h = new THREE.Mesh(new THREE.SphereGeometry(.9, 12, 8), fxMat(0xffffff)); h.position.set(1.6, .9, 0); g.add(h);
    const halo = new THREE.Mesh(new THREE.SphereGeometry(3.2, 16, 12), fxMat(0xff9f9f, .22)); g.add(halo); g.userData.halo = halo;
  },
  oxygen(g) { g.add(new THREE.Mesh(new THREE.SphereGeometry(1.05, 16, 12), fxMat(0xff4d4d))); },
  weld(g) {     // two bonds between the welded letters (C5-C5 and C6-C6)
    for (let i = 0; i < 2; i++) g.add(new THREE.Mesh(new THREE.CylinderGeometry(.55, .55, 1, 8), fxMat(0xeedcff)));
  },
  bap(g) {      // benzo[a]pyrene: five fused six-carbon rings, flat
    const mat = new THREE.MeshStandardMaterial({ color: 0x77705f, roughness: .6, emissive: 0x221f19 });
    const R = 1.4, w = R * Math.sqrt(3);   // hexagon circumradius 1.4 Å = C-C bond length
    // pyrene (4 rings) plus one benzo ring
    [[0, 0], [w, 0], [w / 2, 1.5 * R], [w * 1.5, 1.5 * R], [-w / 2, -1.5 * R]].forEach(([x, y]) => {
      const h = new THREE.Mesh(new THREE.CylinderGeometry(R * .93, R * .93, .7, 6), mat); h.rotation.x = Math.PI / 2; h.rotation.y = Math.PI / 6; h.position.set(x, y, 0); g.add(h);
    });
  },
  flash(g) { g.add(new THREE.Mesh(new THREE.SphereGeometry(3, 16, 12), fxMat(0xffffff, .9))); },
};
// put a template-local point of nucleotide n into world (root) space
const dmgAt = (n, local, out) => out.copy(local).applyMatrix4(n.matrix);

// ---------- shared: the duplex, its new strands, and the two rounds of copying ----------
// N: new partners for strand 1 (sit where strand 2 was). R: new partners for N (sit where strand 1 was).
function dmgDuplex(P, site, wrong) {
  buildIdeal(DMG.seq);
  const N = M.N, mut = COMP[wrong];
  P.N = []; P.R = [];
  for (let k = 0; k < N; k++) {
    const nb = k === site ? wrong : COMP[M.seq[k]], rb = k === site ? mut : M.seq[k];
    P.N.push(addNuc({ strand: 'N2', base: nb, key: 'd' + nb, k, flip: true }));
    P.R.push(addNuc({ strand: 'N1', base: rb, key: 'd' + rb, k }));
  }
  for (let k = 0; k < N; k++) {
    if (k > 0) addLink(P.N[k], P.N[k - 1]);
    if (k + 1 < N) addLink(P.R[k], P.R[k + 1]);
    P.N[k].pair = addPair(M.S1[k], P.N[k]);
    P.R[k].pair = addPair(P.R[k], P.N[k]);
  }
  P.site = site; P.after = dmgMut(site, mut);
  P.pol = protein('DNA polymerase', 0x46d1c6, shapes.hand, V3(0, -16, 0));
  P.proteins.push(P.pol);
}
// one strand drifts away (d 0..1), and a new strand flies in letter by letter (f 0..1)
const DRIFT = 22;
function dmgCopyLayout(P, frameAt, r1, r2, s1Tweak) {
  const N = M.N, d1 = ease(dseg(r1, 0, .35)), f1 = dseg(r1, .15, 1), d2 = ease(dseg(r2, 0, .35)), f2 = dseg(r2, .15, 1);
  for (let k = 0; k < N; k++) {
    frameAt(k, _fr);
    // strand 1 (old): stays through round 1, drifts up in round 2
    const s1 = M.S1[k];
    setNuc(s1, _fr); if (s1Tweak) s1Tweak(s1, k);
    if (d2 > 0) { s1.matrix.premultiply(_m.makeTranslation(0, DRIFT * d2, 9 * d2)); s1.on = d2 < 1; }
    // strand 2 (old): drifts down in round 1
    const s2 = M.S2[k];
    setNuc(s2, _fr);
    if (d1 > 0) { s2.matrix.premultiply(_m.makeTranslation(0, -DRIFT * d1, 9 * d1)); s2.on = d1 < 1; }
    // new strands fill in 5'->3' behind a polymerase
    const tN = (f1 * (N + 5) - (N - 1 - k)) / 4;   // N is built 5'->3', which runs right to left here
    const n = P.N[k]; if (tN > 0) { setNuc(n, _fr); flyIn(n, tN); } else n.on = false;
    const tR = (f2 * (N + 5) - k) / 4;
    const r = P.R[k]; if (tR > 0) { setNuc(r, _fr); flyIn(r, tR); } else r.on = false;
  }
  const front = r2 > 0 ? (f2 > 0 && f2 < 1 ? clamp(f2 * (N + 5) - 4, 0, N - 1) : -1) : (f1 > 0 && f1 < 1 ? clamp(N - 1 - (f1 * (N + 5) - 4), 0, N - 1) : -1);
  P.pol.show(front >= 0);
  if (front >= 0) setPose(P.pol, V3(xOf(front), r2 > 0 ? 13 : -13, 6), V3(r2 > 0 ? 1 : -1, 0, 0), V3(0, r2 > 0 ? 1 : -1, 0));
}
function dmgFocus(P, list) {   // dim everything but these nucleotides (null: nothing dimmed)
  const key = list ? list.map(n => n.id).join() : '';
  if (key === P.focusKey) return;
  P.focusKey = key;
  M.nucs.forEach(n => { n.focus = false; });
  if (list) list.forEach(n => { n.focus = true; });
  M.focusOn = !!list; colorsDirty = true;
}
// steer the camera to a close-up (a point in root space), or back to the whole molecule (null)
function dmgCam(P, v, r = 30) { P.focus = v ? { c: v.clone(), r } : null; }
// ---------- strip: the gene before and after, and the protein each one makes ----------
function dmgStripHTML(P) {
  const S = P.strip || {};
  const letters = (seq, mark, gone) => seq.split('').map((b, i) => {
    const sp = i > DMG.gene && (i - DMG.gene) % 3 === 0 ? ' sp' : '';
    const cls = (mark && mark.includes(i) ? ' lk' : '') + (gone && gone.includes(i) ? ' gone' : '') + (i < DMG.gene ? ' pre' : '') + sp;
    return `<i class="${b}${cls}">${b}</i>`;
  }).join('');
  const prot = (seq, ref) => { const r = dmgProtein(seq), refA = ref ? dmgProtein(ref).aa : r.aa;
    return r.aa.split('').map((a, i) => `<i class="aa${a !== refA[i] ? ' lk' : ''}">${a}</i>`).join('') + (r.stop ? '<i class="aa st">stop</i>' : '<i class="aa st">…</i>'); };
  let h = `<div class="lstrip dstrip"><div class="lrow"><span class="lbl">Before 5′</span><span class="cc">${letters(DMG.seq, S.markBefore, S.goneBefore)}</span><span class="lbl">3′</span></div>
    <div class="lrow"><span class="lbl">protein</span><span class="cc">${prot(DMG.seq)}</span></div>`;
  if (S.after) h += `<div class="lrow"><span class="lbl">${S.afterLabel || 'After'} 5′</span><span class="cc">${letters(S.after, S.markAfter)}</span><span class="lbl">3′</span></div>
    <div class="lrow"><span class="lbl">protein</span><span class="cc">${prot(S.after, DMG.seq)}</span></div>`;
  if (S.note) h += `<p class="lnote">${S.note}</p>`;
  return h + '</div>';
}
function dmgStrip(P, s) {   // set the strip state; re-render only when it changes
  const key = JSON.stringify(s);
  if (key === P.stripKey) return;
  P.stripKey = key; P.strip = s; stripEl.innerHTML = dmgStripHTML(P);
  const lk = stripEl.querySelector('.cc i.lk');   // on narrow screens, bring the changed letter into view
  if (lk && stripEl.scrollWidth > stripEl.clientWidth) stripEl.scrollLeft = Math.max(0, lk.offsetLeft - stripEl.clientWidth / 2);
}

// ---------- 1 · Sunlight: a pyrimidine dimer ----------
PROCS.uv = {
  title: 'Sunlight damages DNA', duration: 66, scheme: 'base',
  label: () => 'UV damage · the GENETICS gene, 42 base pairs',
  setup(P) {
    const U = DMG.uv;
    dmgDuplex(P, U.k2, 'A');
    const S1 = M.S1;
    P.photon = fxObj(FX.photon); P.weld = fxObj(FX.weld); P.flash = fxObj(FX.flash);
    P.repair = protein('Repair proteins', 0x86efac, shapes.hand, V3(0, 18, 0));
    P.lig = protein('Ligase', 0xffd166, (g, c) => shapes.torus(g, c, 11, 2.2), V3(0, 18, 0), null, { ring: true });
    P.proteins.push(P.photon, P.weld, P.flash, P.repair, P.lig);
    P.cuts = M.links.filter(l => (l.a === S1[U.patch[0] - 1] && l.b === S1[U.patch[0]]) || (l.a === S1[U.patch[1]] && l.b === S1[U.patch[1] + 1]));
    P.c5 = dmgLocal('dT', 'C5'); P.c6 = dmgLocal('dT', 'C6'); P.c5c = dmgLocal('dC', 'C5'); P.c6c = dmgLocal('dC', 'C6');
    const x1 = () => _v3.set(0, 0, 0).add(dmgAt(S1[U.k1], DEFS.dT.baseC, _v1)).add(dmgAt(S1[U.k2], DEFS.dC.baseC, _v2)).multiplyScalar(.5);
    P.weldAt = x1;
    addTag('UV light', 'note', out => P.p > .02 && P.p < .13 ? out.copy(P.photon.group.position).add(_v3.set(-8, 6, 0)) : null, '#c49bff');
    addTag('T and C welded', 'note', out => (P.p > .16 && P.p < .31) || (P.p > .52 && P.p < .57) ? out.copy(x1()).add(_v3.set(0, 22, 4)) : null);
    addTag('A goes in across from the damaged C', 'note', out => P.p > .62 && P.p < .74 && P.N[U.k2].on ? dmgAt(P.N[U.k2], DEFS.dA.baseC, out).add(_v3.set(0, -20, 0)) : null);
    addTag('T–A, where C–G used to be', 'note', out => P.p > .86 && P.R[U.k2].on ? dmgAt(P.R[U.k2], DEFS.dT.baseC, out).add(_v3.set(0, 20, 0)) : null);
    P.steps = [
      [0, 'Sunlight includes ultraviolet (UV) light. UV doesn’t have enough energy to knock atoms loose, but DNA’s letters absorb it.'],
      [.12, 'Here UV hits a T and the C next to it on the same strand. The energy makes the two letters bond to each other. This weld is called a pyrimidine dimer. When both letters are T’s, it’s called a thymine dimer, the most common kind.'],
      [.2, 'The weld puts a kink in the DNA, and the welded letters can’t pair properly. Repair proteins move along DNA looking for kinks like this.'],
      [.3, 'Most of the time, repair gets there first. Proteins cut the damaged strand on both sides of the weld and remove the piece. In human cells the piece is about 30 letters long; it’s shorter here.'],
      [.39, 'DNA polymerase fills the gap, copying the other strand, and ligase seals it. The DNA is exactly as it was before.'],
      [.5, 'Now run it again, but this time the cell copies its DNA before the weld is repaired.'],
      [.56, 'The strands separate and a backup polymerase copies straight across the weld. Over time the welded C changes chemically and pairs like a T, so it gets an A partner instead of a G.'],
      [.72, 'The new strand now carries the mistake. When it is copied in turn, the A gets a T partner.'],
      [.86, 'A C–G pair has become T–A for good: a mutation. Here TCT (serine) becomes TTT (phenylalanine), so the protein ends in F instead of S. Changes like this, C to T next to another C or T, are sunlight’s fingerprint in skin cancer DNA.'],
    ];
  },
  strip(P) { P.stripKey = null; this.stripFor(P, P.p); },
  stripFor(P, p) {
    const U = DMG.uv, pr = U.patch;
    const patchK = Array.from({ length: pr[1] - pr[0] + 1 }, (_, i) => pr[0] + i);
    if (p < .12) dmgStrip(P, { note: 'Strand 1 of the GENETICS gene. Its protein reads MGENETICS. Watch the T and C in TCT, the last codon before the stop.' });
    else if (p < .3) dmgStrip(P, { markBefore: [U.k1, U.k2], note: 'The welded T and C are boxed.' });
    else if (p < .5) dmgStrip(P, { markBefore: [U.k1, U.k2], goneBefore: p > .33 && p < .45 ? patchK : null, after: p > .47 ? DMG.seq : null, afterLabel: 'Repaired',
      note: p > .47 ? 'Repaired: the same letters as before.' : 'The faded letters are the piece being cut out and replaced.' });
    else if (p < .86) dmgStrip(P, { markBefore: [U.k1, U.k2], note: 'Copying before repair…' });
    else dmgStrip(P, { markBefore: [U.k2], after: P.after, markAfter: [U.k2], afterLabel: 'Mutated', note: 'C→T: the codon TCT (serine) becomes TTT (phenylalanine).' });
  },
  apply(P, p) {
    const U = DMG.uv, S1 = M.S1, N = M.N, pr = U.patch;
    // weld strength: forms at .12-.17, gone once repaired (.47), forms again at .5-.53 for the replay
    const w1 = ease(dseg(p, .12, .17)) * (p < .47 ? 1 : 0), w2 = ease(dseg(p, .5, .53));
    const weld = Math.max(w1, w2);
    const r2 = dseg(p, .72, .85), present = 1 - ease(dseg(r2, 0, .35));   // strand 1 leaves in round 2
    const kink = p < .5 ? ease(dseg(p, .17, .22)) * (1 - ease(dseg(p, .39, .47))) : ease(dseg(p, .52, .55));
    const bend = 9 * Math.PI / 180 * Math.min(1, kink) * present, piv = xOf(U.k1 + .5);
    const frameAt = (k, out) => {
      straightFrame(out, k);
      if (bend && k > U.k1) { _m2.makeTranslation(-piv, 0, 0); _m2.premultiply(_m.makeRotationZ(-bend)); _m2.premultiply(_m.makeTranslation(piv, 0, 0)); out.premultiply(_m2); }
      return out;
    };
    const tweak = (n, k) => {   // the two welded letters lean toward each other
      if (!weld) return;
      if (k === U.k1) n.matrix.premultiply(_m.makeTranslation(.9 * weld, 0, 0));
      if (k === U.k2) n.matrix.premultiply(_m.makeTranslation(-.9 * weld, 0, 0));
    };
    const r1 = p < .5 ? 0 : dseg(p, .56, .71);
    dmgCopyLayout(P, frameAt, r1, r2, tweak);
    // repair (first run only): cut out the patch, lift it away, fly it back in fresh
    const lift = ease(dseg(p, .32, .37)), fill = dseg(p, .39, .47);
    if (p >= .31 && p < .5) {
      for (let k = pr[0]; k <= pr[1]; k++) {
        const n = S1[k];
        if (fill <= 0) { if (lift > 0) { n.matrix.premultiply(_m.makeTranslation(0, 26 * lift, 10 * lift)); n.on = lift < 1; } }
        else { frameAt(k, _fr); setNuc(n, _fr); const t = (fill * (pr[1] - pr[0] + 5) - (k - pr[0])) / 4; if (t > 0) flyIn(n, t); else n.on = false; }
      }
    }
    P.cuts.forEach(l => { l.cut = p >= .31 && p < .48; });
    // weld bonds
    P.weld.show(weld > .05 && present > .5 && !(p >= .31 && p < .5));
    if (P.weld.group.visible) {
      const a = S1[U.k1], b = S1[U.k2];
      [[P.c5, P.c5c], [P.c6, P.c6c]].forEach(([la, lb], i) => {
        dmgAt(a, la, _pa); dmgAt(b, lb, _pb); const len = _pa.distanceTo(_pb);
        const m = P.weld.group.children[i];
        m.position.copy(_pa).add(_pb).multiplyScalar(.5); m.quaternion.setFromUnitVectors(UP, _v1.subVectors(_pb, _pa).normalize()); m.scale.set(weld, len, weld);
      });
    }
    // the photon: arrives at .12 (and again at .5 for the replay)
    const ph = p < .5 ? dseg(p, .02, .12) : dseg(p, .5, .52);
    P.photon.show(ph > 0 && ph < 1);
    if (ph > 0 && ph < 1) {
      const tgt = P.weldAt().clone(), dir = V3(.45, -1, -.35).normalize();
      P.photon.group.position.copy(tgt).addScaledVector(dir, -90 * (1 - ph));
      P.photon.group.quaternion.setFromUnitVectors(UP, dir);
    }
    const fl = (p > .12 && p < .145) || (p > .52 && p < .535);
    P.flash.show(fl); if (fl) { P.flash.group.position.copy(P.weldAt()); P.flash.group.scale.setScalar(1 + Math.sin(p * 400) * .3); }
    // repair proteins and ligase
    const rp = dseg(p, .22, .3), ro = dseg(p, .37, .4);
    P.repair.show(p > .22 && p < .4);
    setPose(P.repair, V3(lerp(xOf(5), xOf(U.k1), ease(rp)), 15 + 30 * ease(ro), 8), V3(1, 0, 0), V3(0, 1, 0));
    P.lig.show(p > .45 && p < .5);
    setPose(P.lig, V3(xOf(pr[0] - .5) + (xOf(pr[1] + .5) - xOf(pr[0] - .5)) * ease(dseg(p, .45, .49)), 0, 0), V3(1, 0, 0), V3(0, 1, 0));
    // who is in focus
    if (p > .12 && p < .3) dmgFocus(P, [S1[U.k1], S1[U.k2]]);
    else if (p > .62 && p < .72) dmgFocus(P, [S1[U.k2], P.N[U.k2], S1[U.k1], P.N[U.k1]]);
    else if (p > .86) dmgFocus(P, [P.R[U.k2], P.N[U.k2]]);
    else dmgFocus(P, null);
    const close = (p > .12 && p < .3) || (p > .5 && p < .56);
    dmgCam(P, close ? P.weldAt() : (p > .62 && p < .72) || p > .86 ? V3(xOf(U.k2), 0, 0) : null, p > .6 ? 38 : 30);
    this.stripFor(P, p);
  },
};

// ---------- 2 and 3 · a changed letter: 8-oxo-G (radiation) and a benzo[a]pyrene adduct (smoke) ----------
function letterProc(kind) {
  const ox = kind === 'oxidize', site = DMG[kind].k;
  return {
    title: ox ? 'Radiation changes a letter' : 'Smoke changes a letter', duration: 50, scheme: 'base',
    label: () => (ox ? 'Oxidized G' : 'A chemical stuck to G') + ' · the GENETICS gene, 42 base pairs',
    setup(P) {
      dmgDuplex(P, site, 'A');
      const g = M.S1[site];
      if (ox) { P.streak = fxObj(FX.streak); P.agent = fxObj(FX.oh); P.mark = fxObj(FX.oxygen); P.flash = fxObj(FX.flash); P.proteins.push(P.streak, P.agent, P.mark, P.flash); }
      else { P.agent = fxObj(FX.bap); P.proteins.push(P.agent); }
      const T0 = ox ? .27 : .28;
      P.T0 = T0;
      if (ox) {
        addTag('X-ray', 'note', out => P.p > .05 && P.p < .12 ? out.copy(P.streak.group.position).add(_v3.set(8, 4, 0)) : null, '#dbe7ff');
        addTag('OH radical (from water)', 'note', out => P.p > .12 && P.p < T0 ? out.copy(P.agent.group.position).add(_v3.set(0, 7, 0)) : null, '#ff9f9f');
        addTag('8-oxo-G', 'note', out => P.p > T0 && P.p < .7 && M.S1[site].on ? dmgAt(g, DMG_LOC.o8, out).add(_v3.set(0, 9, 4)) : null);
      } else {
        addTag('benzo[a]pyrene (from smoke)', 'note', out => P.p > .06 && P.p < T0 ? out.copy(P.agent.group.position).add(_v3.set(0, 9, 0)) : null);
        addTag('G with a chemical stuck on', 'note', out => P.p > T0 && P.p < .7 && M.S1[site].on ? dmgAt(g, DMG_LOC.n2, out).add(_v3.set(0, 14, 4)) : null);
      }
      addTag('A goes in across from it', 'note', out => P.p > .48 && P.p < .6 && P.N[site].on ? dmgAt(P.N[site], DEFS.dA.baseC, out).add(_v3.set(0, -20, 0)) : null);
      addTag('T–A, where G–C used to be', 'note', out => P.p > .8 && P.R[site].on ? dmgAt(P.R[site], DEFS.dT.baseC, out).add(_v3.set(0, 20, 0)) : null);
      P.steps = ox ? [
        [0, 'X-rays and gamma rays carry so much energy that they knock electrons off molecules. A cell is mostly water, so that’s what they hit most.'],
        [.12, 'A broken water molecule becomes a hydroxyl radical (OH): a very reactive fragment that bonds to the first molecule it bumps into. About two-thirds of the DNA damage from X-rays happens this way.'],
        [.27, 'This one hits a G and adds an oxygen atom (red), turning it into 8-oxo-G. It looks almost the same, but it can flip and pair like a T.'],
        [.38, 'Repair enzymes usually find 8-oxo-G and cut it out. But if the cell copies its DNA first, the strands separate, and polymerase often puts an A across from the 8-oxo-G instead of a C.'],
        [.6, 'When that new strand is copied, the A gets a T partner.'],
        [.8, 'A G–C pair has become T–A: a mutation. Here GAA (glutamic acid) becomes TAA, a stop codon, so the protein stops after two amino acids: MG instead of MGENETICS.'],
      ] : [
        [0, 'Cigarette smoke contains benzo[a]pyrene, a flat molecule made of five rings of carbon atoms. In the lungs, the body’s own enzymes change it into a form that bonds to DNA.'],
        [.28, 'It bonds to a G, on the edge of the letter that faces the DNA’s narrow groove. A bulky chemical stuck to DNA like this is called an adduct.'],
        [.38, 'Repair proteins can cut out the damaged piece. But if the cell copies its DNA first, the polymerase can’t read the G properly and often puts an A across from it.'],
        [.6, 'When that new strand is copied, the A gets a T partner.'],
        [.8, 'A G–C pair has become T–A: a mutation. Here GGT (glycine) becomes TGT (cysteine): MCENETICS. G-to-T changes like this are common in the lung tumors of smokers.'],
      ];
    },
    strip(P) { P.stripKey = null; this.stripFor(P, P.p); },
    stripFor(P, p) {
      const name = ox ? '8-oxo-G' : 'the G with benzo[a]pyrene stuck on';
      if (p < P.T0) dmgStrip(P, { note: `Strand 1 of the GENETICS gene. Its protein reads MGENETICS. Watch the G in ${DMG.seq.slice(site, site + 3)}, codon ${(site - DMG.gene) / 3 + 1}.` });
      else if (p < .8) dmgStrip(P, { markBefore: [site], note: `The boxed letter is ${name}.` });
      else dmgStrip(P, { markBefore: [site], after: P.after, markAfter: [site], afterLabel: 'Mutated',
        note: ox ? 'G→T: GAA (glutamic acid) becomes TAA, a stop codon.' : 'G→T: GGT (glycine) becomes TGT (cysteine).' });
    },
    apply(P, p) {
      const T0 = P.T0, g = M.S1[site];
      const r1 = dseg(p, .4, .58), r2 = dseg(p, .6, .78);
      dmgCopyLayout(P, (k, out) => straightFrame(out, k), r1, r2);
      const attached = p >= T0 && g.on;
      if (ox) {
        // the X-ray crosses the scene, then the radical drifts in from where it split a water molecule
        const sx = dseg(p, .05, .12);
        P.streak.show(sx > 0 && sx < 1);
        const sdir = V3(-.3, -1, .2).normalize(), mid = V3(xOf(site) + 18, 0, 22);
        if (sx > 0 && sx < 1) { P.streak.group.position.copy(mid).addScaledVector(sdir, -60 + 150 * sx); P.streak.group.quaternion.setFromUnitVectors(UP, sdir); }
        const fl = p > .085 && p < .11; P.flash.show(fl); if (fl) { P.flash.group.position.copy(mid); P.flash.group.scale.setScalar(.6 + Math.sin(p * 500) * .2); }
        const tgt = dmgAt(g, DMG_LOC.o8, new THREE.Vector3());
        const t = ease(dseg(p, .12, T0));
        const wig = (1 - t) * 2.5;
        P.agent.show(p > .1 && p < T0);
        P.agent.group.position.copy(mid).lerp(tgt, t).add(_v3.set(Math.sin(p * 90) * wig, Math.cos(p * 70) * wig, 0));
        P.agent.group.userData.halo.scale.setScalar(1 + Math.sin(p * 200) * .15);
        P.mark.show(attached);
        if (attached) dmgAt(g, DMG_LOC.o8, P.mark.group.position);
      } else {
        // benzo[a]pyrene tumbles in and docks on the G's N2, in the minor groove
        const t = ease(dseg(p, .06, T0));
        const dock = dmgAt(g, DMG_LOC.n2, new THREE.Vector3()), out = _v2.copy(DMG_LOC.n2dir).transformDirection(g.matrix);
        const end = dock.clone().addScaledVector(out, 4.2), start = end.clone().add(V3(-30, 34, 26));
        P.agent.show(p > .05 && (p < T0 || g.on));
        P.agent.group.position.copy(start).lerp(end, t);
        const spin = (1 - t) * 6;
        P.agent.group.quaternion.setFromUnitVectors(V3(0, 0, 1), out);
        P.agent.group.rotateX(spin); P.agent.group.rotateY(spin * .7);
      }
      if (p > T0 && p < .4) dmgFocus(P, [g, M.S2[site]]);
      else if (p > .48 && p < .6) dmgFocus(P, [g, P.N[site]]);
      else if (p > .8) dmgFocus(P, [P.R[site], P.N[site]]);
      else dmgFocus(P, null);
      dmgCam(P, (p > T0 - .02 && p < .4) || (p > .48 && p < .6) || p > .8 ? V3(xOf(site), 0, 0) : null, 34);
      this.stripFor(P, p);
    },
  };
}
PROCS.oxidize = letterProc('oxidize');
PROCS.smoke = letterProc('smoke');

// ---------- 4 · broken strands ----------
PROCS.breaks = {
  title: 'Radiation breaks DNA', duration: 56, scheme: 'base',
  label: () => 'Strand breaks · the GENETICS gene, 42 base pairs',
  setup(P) {
    const B = DMG.breaks;
    buildIdeal(DMG.seq);
    const S1 = M.S1, S2 = M.S2;
    P.nick = M.links.find(l => l.a === S1[B.ss] && l.b === S1[B.ss + 1]);
    P.cut1 = M.links.find(l => l.a === S1[B.c1] && l.b === S1[B.c1 + 1]);
    P.cut2 = M.links.find(l => l.a === S2[B.c2] && l.b === S2[B.c2 - 1]);
    P.join1 = addLink(S1[B.c1], S1[B.c1 + 1 + B.lost]);
    P.join2 = addLink(S2[B.c2], S2[B.c2 - 1 - B.lost]);
    P.lost = []; for (let k = B.c1 + 1; k <= B.c1 + B.lost; k++) P.lost.push(S1[k], S2[k]);
    P.streak = fxObj(FX.streak); P.streak2 = fxObj(FX.streak); P.agent = fxObj(FX.oh); P.flash = fxObj(FX.flash); P.flash2 = fxObj(FX.flash); P.flash3 = fxObj(FX.flash);
    P.lig = protein('Ligase', 0xffd166, (g, c) => shapes.torus(g, c, 11, 2.2), V3(0, 18, 0), null, { ring: true });
    P.kuL = protein('Ku', 0xff9f6b, (g, c) => shapes.torus(g, c, 12, 3), V3(0, 20, 0), null, { ring: true });
    P.kuR = protein('Ku', 0xff9f6b, (g, c) => shapes.torus(g, c, 12, 3), V3(0, 20, 0), null, { ring: true });
    P.proteins.push(P.streak, P.streak2, P.agent, P.flash, P.flash2, P.flash3, P.lig, P.kuL, P.kuR);
    const del = DMG.seq.slice(0, B.c1 + 1) + DMG.seq.slice(B.c1 + 1 + B.lost);
    P.after = del;
    addTag('OH radical', 'note', out => P.p > .1 && P.p < .18 ? out.copy(P.agent.group.position).add(_v3.set(0, 7, 0)) : null, '#ff9f9f');
    addTag('single-strand break', 'note', out => P.p > .18 && P.p < .36 ? atomWorld(S1[B.ss], "O3'", out)?.add(_v3.set(0, 14, 4)) : null);
    addTag('double-strand break', 'note', out => P.p > .48 && P.p < .58 ? out.set((P.xl + P.xr) / 2, 22, 0) : null);
    addTag('2 base pairs lost', 'note', out => P.p > .66 && P.p < .75 ? out.set((P.xl + P.xr) / 2, -22, 0) : null);
    P.steps = [
      [0, 'Radiation can also break DNA’s backbone, the chain of sugars and phosphates. Hydroxyl radicals made from water attack a sugar, and the strand snaps.'],
      [.18, 'One strand is broken but the other is whole: a single-strand break. Cells fix many thousands of these every day.'],
      [.28, 'Ligase seals the gap. The unbroken strand holds everything in place, so nothing is lost.'],
      [.4, 'A dense burst of radiation can break both strands close together: a double-strand break. Now the DNA is in two pieces. This is the most dangerous kind of damage.'],
      [.57, 'Ring-shaped proteins called Ku grab each broken end and hold on.'],
      [.65, 'The ragged ends are trimmed so they can be joined. Here two base pairs are lost.'],
      [.74, 'The ends are pushed together and ligase joins them. The DNA is whole again, but two letters shorter.'],
      [.86, 'Losing two letters shifts how the rest of the gene is read in threes: a frameshift. Every amino acid after the break changes. A cell that has already copied its DNA can repair the break using the copy instead, without losing letters.'],
    ];
  },
  strip(P) { P.stripKey = null; this.stripFor(P, P.p); },
  stripFor(P, p) {
    const B = DMG.breaks, lostK = Array.from({ length: B.lost }, (_, i) => B.c1 + 1 + i);
    if (p < .4) dmgStrip(P, { note: p < .18 ? 'Strand 1 of the GENETICS gene. Its protein reads MGENETICS.' : 'A single-strand break loses no letters: nothing changes.' });
    else if (p < .65) dmgStrip(P, { markBefore: [B.c1, B.c1 + 1], note: 'Both strands are cut between the boxed letters.' });
    else if (p < .86) dmgStrip(P, { goneBefore: lostK, markBefore: lostK, note: 'The faded letters are trimmed away.' });
    else dmgStrip(P, { goneBefore: lostK, markBefore: lostK, after: P.after, markAfter: [B.c1, B.c1 + 1], afterLabel: 'Joined', note: 'Two letters gone: from the break on, every codon is read out of step.' });
  },
  apply(P, p) {
    const B = DMG.breaks, S1 = M.S1, S2 = M.S2, N = M.N;
    // double-strand break: pieces drift apart, ends trimmed, then pushed together
    const apart = ease(dseg(p, .48, .56)) * (1 - ease(dseg(p, .74, .82)));
    const trim = dseg(p, .65, .72), join = ease(dseg(p, .74, .82));
    const o = 9 * apart;
    const right1 = k => k > B.c1, right2 = k => k >= B.c2;
    for (let k = 0; k < N; k++) {
      const shift = (isRight) => {
        if (isRight) { straightFrame(_fr, k - B.lost * join); _fr.premultiply(_m.makeTranslation(o, 0, 0)); }
        else { straightFrame(_fr, k); _fr.premultiply(_m.makeTranslation(-o, 0, 0)); }
        return _fr;
      };
      setNuc(S1[k], shift(right1(k)));
      setNuc(S2[k], shift(right2(k)));
    }
    P.lost.forEach(n => {
      if (trim > 0) { const s = 1 - trim; n.matrix.premultiply(_m.makeTranslation(0, n.strand === 'S1' ? 10 * trim : -10 * trim, 6 * trim)); n.on = s > 0; }
    });
    P.xl = xOf(B.c1) - o; P.xr = xOf(B.c1 + 1) + o;
    // links: the nick (sealed at .36), the double-strand cut, and the two new joins
    P.nick.cut = p >= .18 && p < .36;
    P.cut1.cut = P.cut2.cut = p >= .47;
    P.join1.cut = P.join2.cut = p < .83;
    // radiation: one radical for the nick, a second dense track for the double break
    const s1 = dseg(p, .05, .1), s2 = dseg(p, .41, .47), sdir = V3(-.3, -1, .2).normalize();
    const mid1 = V3(xOf(B.ss) + 16, 4, 20), mid2 = V3(xOf(B.c1 + 1), 0, 0);
    P.streak.show(s1 > 0 && s1 < 1); P.streak.group.position.copy(mid1).addScaledVector(sdir, -60 + 150 * s1); P.streak.group.quaternion.setFromUnitVectors(UP, sdir);
    P.streak2.show(s2 > 0 && s2 < 1); P.streak2.group.position.copy(mid2).addScaledVector(sdir, -60 + 150 * s2); P.streak2.group.quaternion.setFromUnitVectors(UP, sdir);
    const tgt = atomWorld(S1[B.ss + 1], "C4'", new THREE.Vector3()) || V3(xOf(B.ss), 8, 0);
    const t = ease(dseg(p, .1, .18));
    P.agent.show(p > .09 && p < .18);
    P.agent.group.position.copy(mid1).lerp(tgt, t);
    P.agent.group.userData.halo.scale.setScalar(1 + Math.sin(p * 200) * .15);
    const f1 = p > .18 && p < .2, f2 = p > .47 && p < .5;
    P.flash.show(f1); if (f1) atomWorld(S1[B.ss], "O3'", P.flash.group.position);
    P.flash2.show(f2); P.flash3.show(f2);
    if (f2) { atomWorld(S1[B.c1], "O3'", P.flash2.group.position); atomWorld(S2[B.c2], "O3'", P.flash3.group.position); }
    // ligase seals the nick, later the joined break
    const l1 = p > .29 && p < .38, l2 = p > .8 && p < .88;
    P.lig.show(l1 || l2);
    if (l1) setPose(P.lig, V3(lerp(xOf(B.ss - 8), xOf(B.ss + .5), ease(dseg(p, .29, .35))), 0, 0), V3(1, 0, 0), V3(0, 1, 0));
    if (l2) setPose(P.lig, V3(xOf(B.c1 + .5), 0, 0), V3(1, 0, 0), V3(0, 1, 0));
    // Ku rings slide onto each end
    const ku = ease(dseg(p, .57, .63)), kuOn = p > .57 && p < .84;
    P.kuL.show(kuOn); P.kuR.show(kuOn);
    setPose(P.kuL, V3(P.xl - 5 - 30 * (1 - ku), 0, 0), V3(1, 0, 0), V3(0, 1, 0));
    setPose(P.kuR, V3(P.xr + 5 + 30 * (1 - ku), 0, 0), V3(1, 0, 0), V3(0, 1, 0));
    if (p > .18 && p < .38) dmgFocus(P, [S1[B.ss], S1[B.ss + 1], S2[B.ss], S2[B.ss + 1]]);
    else if (p > .65 && p < .74) dmgFocus(P, P.lost);
    else dmgFocus(P, null);
    dmgCam(P, p > .17 && p < .38 ? V3(xOf(B.ss + .5), 0, 0) : null, 32);
    this.stripFor(P, p);
  },
};
