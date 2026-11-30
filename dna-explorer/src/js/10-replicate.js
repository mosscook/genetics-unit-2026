// ---------- processes ----------
const PROCS = {};

// Replication ------------------------------------------------------------
PROCS.replicate = {
  title: 'DNA replication', duration: 34, scheme: 'strand',
  setup(P) {
    buildIdeal(state.seq);
    const N = M.N, S = 8, LEAD = 2.5, LAG = 3;
    P.N1 = []; P.N2 = [];
    for (let k = 0; k < N; k++) {
      P.N1.push(addNuc({ strand: 'N1', base: M.seq[k], key: 'd' + M.seq[k], k }));
      P.N2.push(addNuc({ strand: 'N2', base: COMP[M.seq[k]], key: 'd' + COMP[M.seq[k]], k, flip: true }));
    }
    for (let k = 0; k < N; k++) {
      if (k + 1 < N) addLink(P.N1[k], P.N1[k + 1]);
      P.N1[k].pair = addPair(P.N1[k], M.S2[k]);
      P.N2[k].pair = addPair(M.S1[k], P.N2[k]);
    }
    // Okazaki fragments on the lagging strand (built right to left)
    const nF = Math.ceil(N / S);
    P.frags = [];
    for (let j = 0; j < nF; j++) {
      const ks = j * S, ke = Math.min((j + 1) * S - 1, N - 1);
      P.frags.push({ ks, ke, start: ke + LAG, done: ke + LAG + (ke - ks) });
    }
    const fEnd = N - 1 + LAG + S + 4;
    P.frags.forEach((fr, j) => { const nx = P.frags[j + 1]; fr.repl = nx ? nx.done + 1.5 : fEnd - 2.5; });
    for (let k = 1; k < N; k++) {
      const l = addLink(P.N2[k], P.N2[k - 1]);
      const j = Math.floor((k - 1) / S);
      if (k % S === 0) l.nick = P.frags[j].repl + .8;
    }
    Object.assign(P, { S, LEAD, LAG, fEnd });
    // arm shape relative to the fork: heading relaxes from 58° to 9°
    const step = .05, Dmax = N + 30, psi0 = 58 * Math.PI / 180, psi1 = 9 * Math.PI / 180, Ls = 14;
    P.arm = [];
    let x = 0, y = 0;
    for (let i = 0; i <= Dmax / step; i++) {
      const s = i * step * RISE, psi = psi1 + (psi0 - psi1) * Math.exp(-s / Ls);
      P.arm.push([x, y, psi]);
      x -= Math.cos(psi) * step * RISE; y += Math.sin(psi) * step * RISE;
    }
    P.armStep = step;
    P.prot = {
      topo: protein('Topoisomerase', 0x9b8cff, shapes.clamp2, V3(0, 18, 0), '1A36', { ghost: true, labelReal: V3(0, 40, 0) }),
      heli: protein('Helicase', 0xff8f5a, (g, c) => shapes.ring(g, c, 9, 2.8, 6), V3(6, -16, 0), '2GXA', { ring: true, labelReal: V3(10, -58, 0) }),
      polL: protein('DNA polymerase', 0x46d1c6, shapes.hand, V3(0, 16, 0), '1T7P', { blobOffset: V3(0, 9, 0), labelReal: V3(0, 52, 0) }),
      clampL: protein('Sliding clamp', 0xc9d4ff, shapes.torus, V3(-4, 18, 0), '1AXC', { ring: true, labelReal: V3(-30, 40, 0) }),
      polG: protein('DNA polymerase', 0x46d1c6, shapes.hand, V3(0, -16, 0), '1T7P', { blobOffset: V3(0, 9, 0), labelReal: V3(0, -52, 0) }),
      prim: protein('Primase', 0xff6fb8, shapes.small, V3(0, -12, 0), '1DDE', { labelReal: V3(0, -34, 0) }),
      lig: protein('Ligase', 0xffd166, (g, c) => shapes.torus(g, c, 11, 2.2), V3(0, -18, 0), '1X9N', { ring: true, ghost: true, labelReal: V3(0, -42, 0) }),
    };
    P.proteins = Object.values(P.prot);
    const pOf = f => (f + 2) / (fEnd + 2);
    P.pOf = pOf;
    P.steps = [
      [0, 'Topoisomerase works ahead of the fork, releasing the twist that builds up as the helix unwinds.'],
      [pOf(.4), 'Helicase unzips the double helix, breaking the hydrogen bonds that hold each base pair together.'],
      [pOf(LEAD + .8), 'DNA polymerase reads each exposed base and adds its partner: A with T, G with C. New DNA is always built 5′→3′.'],
      [pOf(P.frags[0].start - 1.4), 'The other strand runs the opposite way, so it is built backwards in short pieces called Okazaki fragments. Primase starts each one with an RNA primer (pink).'],
      [pOf(P.frags[0].repl - .5), 'Primers are swapped for DNA, then ligase seals the gap between fragments.'],
      [.93, 'Done: two identical DNA molecules, each made of one old strand and one new strand.'],
    ];
  },
  armAt(P, d, sgn, xf) {
    const i = clamp(d / P.armStep, 0, P.arm.length - 2), i0 = Math.floor(i), t = i - i0;
    const a = P.arm[i0], b = P.arm[i0 + 1];
    return { x: xf + lerp(a[0], b[0], t), y: sgn * lerp(a[1], b[1], t), phi: -sgn * lerp(a[2], b[2], t) };
  },
  apply(P, p) {
    const N = M.N, f = -2 + p * (P.fEnd + 2), xf = (f - (N - 1) / 2) * RISE;
    const frL = new THREE.Matrix4(), frG = new THREE.Matrix4();
    let primerChange = false;
    for (let k = 0; k < N; k++) {
      const d = f - k, s1 = M.S1[k], s2 = M.S2[k], n1 = P.N1[k], n2 = P.N2[k];
      if (d <= 0) {
        straightFrame(_fr, k); setNuc(s1, _fr); setNuc(s2, _fr); s1.pair.on = true;
        n1.on = false; n2.on = false; n1.pair.on = n2.pair.on = false;
        if (n2.primer) { n2.primer = false; primerChange = true; }
        continue;
      }
      s1.pair.on = false;
      const L = this.armAt(P, d, 1, xf), G = this.armAt(P, d, -1, xf);
      angFrame(frL, L.x, L.y, 0, L.phi, k); angFrame(frG, G.x, G.y, 0, G.phi, k);
      setNuc(s2, frL); setNuc(s1, frG);
      const tl = d - P.LEAD;
      if (tl > 0) { setNuc(n1, frL); flyIn(n1, tl); n1.pair.on = tl >= 1; } else { n1.on = false; n1.pair.on = false; }
      const fr = P.frags[Math.floor(k / P.S)];
      const tg = f - (fr.start + (fr.ke - k));
      if (tg > 0) { setNuc(n2, frG); flyIn(n2, tg); n2.pair.on = tg >= 1; } else { n2.on = false; n2.pair.on = false; }
      const isPrimer = tg > 0 && fr.ke - k < 2 && f < fr.repl;
      if (isPrimer !== n2.primer) { n2.primer = isPrimer; primerChange = true; }
    }
    M.links.forEach(l => { if (l.nick !== undefined) l.cut = f < l.nick; });
    if (primerChange) colorsDirty = true;
    // proteins
    // proteins: each real structure is posed on the DNA by its own DNA axis (or ring axis)
    const pr = P.prot, xR = (N - 1) / 2 * RISE;
    let si = 0; P.steps.forEach((st, j) => { if (p >= st[0]) si = j; });
    const focus = [['topo'], ['heli'], ['polL', 'clampL'], ['prim', 'polG'], ['lig', 'polG'], null][si];
    Object.entries(pr).forEach(([key, pg]) => {
      const dim = !!focus && !focus.includes(key);
      if (pg.view) pg.view.setDim(dim);
      pg.tag.el.style.opacity = dim ? '.35' : '1';
    });
    const X = V3(1, 0, 0), Y = V3(0, 1, 0), Zv = V3(0, 0, 1);
    const at = A => V3(A.x, A.y, 0), dirOf = A => V3(Math.cos(A.phi), Math.sin(A.phi), 0);
    const away = (d, sy) => { const w = V3(-d.y, d.x, 0); return w.y * sy < 0 ? w.negate() : w; };
    const xT = xf + 9 * RISE;
    pr.topo.show(xT < xR + 4 && f > -2);
    setPose(pr.topo, V3(Math.max(xT, -xR), 0, 0), X, Y);
    const H = this.armAt(P, .7, -1, xf);
    pr.heli.show(f > -1.5 && f < N - .5);
    setPose(pr.heli, at(H), dirOf(H), Zv);
    const PL = this.armAt(P, P.LEAD, 1, xf), CL = this.armAt(P, P.LEAD + 4.5, 1, xf);
    const leadOn = f > P.LEAD - .5 && f < N - 1 + P.LEAD + 1.5;
    pr.polL.show(leadOn); pr.clampL.show(leadOn);
    const dL = dirOf(PL); setPose(pr.polL, at(PL), dL, away(dL, 1));
    setPose(pr.clampL, at(CL), dirOf(CL), Zv);
    // lagging polymerase: the fragment being built right now
    let act = null;
    P.frags.forEach(fr => { if (f >= fr.start - .2 && f <= fr.done + 1) act = fr; });
    pr.polG.show(!!act);
    if (act) {
      const kS = clamp(act.ke - (f - act.start), act.ks, act.ke);
      const G = this.armAt(P, f - kS, -1, xf), dG = dirOf(G).negate();
      setPose(pr.polG, at(G), dG, away(dG, -1));
    }
    let prim = null; P.frags.forEach(fr => { if (f > fr.start - 1.6 && f < fr.start + .6) prim = fr; });
    pr.prim.show(!!prim);
    if (prim) { const G = this.armAt(P, f - prim.ke, -1, xf); setPose(pr.prim, at(G).add(V3(0, -18, 8)), X, Y); }
    let lig = null; P.frags.forEach((fr, j) => { if (j + 1 < P.frags.length && f > fr.repl - .3 && f < fr.repl + 1.8) lig = fr; });
    pr.lig.show(!!lig);
    if (lig) { const G = this.armAt(P, f - (lig.ke + .5), -1, xf), dG = dirOf(G); setPose(pr.lig, at(G), dG, away(dG, -1)); }
    // strip marks
    const fk = Math.floor(f);
    stripMarks((b, n, k) => { b.classList.toggle('done', k < f - P.LEAD); b.classList.toggle('cur', k === fk + 1); });
  },
};

