// EcoRI ------------------------------------------------------------
PROCS.cut = {
  title: 'Cutting with EcoRI', duration: 24, scheme: 'base',
  setup(P) {
    if (state.seq.indexOf('GAATTC') < 0) setSequence('gene');   // needs its GAATTC site
    buildIdeal(state.seq);
    const s = P.site = M.seq.indexOf('GAATTC');
    P.cuts = M.links.filter(l => (l.a === M.S1[s] && l.b === M.S1[s + 1]) || (l.a === M.S2[s + 5] && l.b === M.S2[s + 4]));
    P.prot = {
      eco: protein('EcoRI', 0x46d1c6, shapes.dimer, V3(0, 20, 0), '1ERI', { ghost: true, labelReal: V3(0, 46, 0) }),
      f1: protein('cut', 0xffffff, shapes.flash, new THREE.Vector3(0, 7, 0)),
      f2: protein('cut', 0xffffff, shapes.flash, new THREE.Vector3(0, -7, 0)),
    };
    P.proteins = Object.values(P.prot);
    P.f1 = P.prot.f1; P.f2 = P.prot.f2; P.f1.frame = P.f2.frame = false;
    P.sticky = [
      addTag('sticky end 5′-AATT', 'note', out => P.p > .62 ? atomWorld(M.S2[s + 2], "C1'", out)?.add(_v3.set(-4, -11, 0)) : null),
      addTag('sticky end 5′-AATT', 'note', out => P.p > .62 ? atomWorld(M.S1[s + 3], "C1'", out)?.add(_v3.set(4, 11, 0)) : null),
    ];
    P.steps = [
      [0, 'EcoRI slides along the DNA, checking the bases through the grooves.'],
      [.33, 'It stops at GAATTC. This site is a palindrome: both strands read GAATTC from 5′ to 3′.'],
      [.49, 'EcoRI cuts the backbone of each strand between G and A.'],
      [.6, 'The four base pairs in the middle let go, leaving single-stranded sticky ends (AATT) on each piece.'],
      [.86, 'Sticky ends can pair with any other DNA cut by EcoRI. Scientists use this to paste genes into new DNA.'],
    ];
  },
  apply(P, p) {
    const N = M.N, s = P.site;
    const o = 16 * ease((p - .56) / .3);
    const fr = new THREE.Matrix4();
    for (let k = 0; k < N; k++) {
      straightFrame(fr, k);
      const L1 = k <= s, L2 = k <= s + 4;
      setNuc(M.S1[k], fr); M.S1[k].matrix.premultiply(_m.makeTranslation(L1 ? -o : o, 0, 0));
      setNuc(M.S2[k], fr); M.S2[k].matrix.premultiply(_m.makeTranslation(L2 ? -o : o, 0, 0));
      M.S1[k].pair.on = !(p >= .53 && k > s && k <= s + 4);
    }
    P.cuts.forEach(l => { l.cut = p >= .5; });
    const xc = (s + 2.5 - (N - 1) / 2) * RISE, x0 = (-(N - 1) / 2 - 3) * RISE;
    const eco = P.prot.eco; eco.show(p < .9);
    const close = smooth(.33, .45, p) - smooth(.58, .7, p);
    const xE = lerp(x0, xc, ease(p / .33)), kE = xE / RISE + (N - 1) / 2;
    const groove = V3(1, 0, 0).transformDirection(straightFrame(new THREE.Matrix4(), kE));  // tracks the major groove as it slides
    setPose(eco, V3(xE, 0, 0).addScaledVector(groove, 34 * smooth(.6, .86, p)), V3(1, 0, 0), groove);
    eco.blobObj.userData.lobes.forEach((lb, i) => { lb.position.z = (i ? 1 : -1) * lerp(22, 14, close); });
    const fl = p >= .5 && p < .6;
    const pulse = fl ? 1 + Math.sin((p - .5) * 60) * .35 : 0;
    [[P.f1, M.S1[s], "O3'"], [P.f2, M.S2[s + 5], "O3'"]].forEach(([pg, n, at]) => {
      pg.show(fl); if (fl) { atomWorld(n, at, pg.group.position); pg.group.scale.setScalar(pulse); }
    });
    stripMarks((b, n, k) => {
      b.classList.toggle('site', k >= s && k <= s + 5);
      b.classList.toggle('cutL', p >= .5 && ((n.strand === 'S1' && k === s) || (n.strand === 'S2' && k === s + 4)));
    });
  },
};

