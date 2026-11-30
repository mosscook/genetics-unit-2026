// Nucleosome ------------------------------------------------------------
PROCS.pack = {
  title: 'Packing into a nucleosome', duration: 30, scheme: 'strand', style: 'cartoon',
  setup(P) {
    let seq = ''; while (seq.length < 147) seq += state.seq;
    buildIdeal(seq.slice(0, 147));
    P.R = 47.5; P.h = 26 / (2 * Math.PI); P.L = Math.hypot(P.R, P.h); P.c = 73;
    P.half = (73 * RISE) / P.L;
    P.prot = { oct: protein('Histone octamer', 0x9fb4d8, shapes.octamer, V3(0, 0, 30), '1KX5', { labelReal: V3(0, 0, 48),
      onLoad: D => { if (D.frameM && D.frameM.length > 100 && state.proc === P) applyProc(); } }) };
    P.proteins = Object.values(P.prot);
    P.steps = [
      [0, 'Each of your cells holds about 2 meters of DNA. To fit inside, it winds around protein spools.'],
      [.1, 'Eight histone proteins, two each of H2A, H2B, H3 and H4, form the spool.'],
      [.3, 'Histones are positively charged and DNA\'s backbone is negative, so 147 base pairs wrap about 1.7 times around them.'],
      [.88, 'This bead is a nucleosome. Long strings of them coil and fold again and again to form chromosomes.'],
    ];
  },
  apply(P, p) {
    const N = M.N, W = P.half * ease((p - .3) / .55);
    const pos = new THREE.Vector3(), T = new THREE.Vector3(), Nn = new THREE.Vector3(), X = new THREE.Vector3(), fr = new THREE.Matrix4();
    const at = (th) => {
      pos.set(P.R * Math.sin(th), -P.R * Math.cos(th), -P.h * th);
      T.set(P.R * Math.cos(th), P.R * Math.sin(th), -P.h).multiplyScalar(1 / P.L);
      Nn.set(-Math.sin(th), Math.cos(th), 0);
      X.crossVectors(Nn, T);
    };
    const D = P.prot.oct.view && P.prot.oct.view.real ? P.prot.oct.view.P : null;
    if (D && D.frameM && D.frameM.length > 100) {
      // real path: our base pairs sit exactly where 1KX5's DNA is; outside the wrap they continue straight
      const F = D.frameM, cd = Math.floor(F.length / 2), Wb = 73.5 * ease((p - .3) / .55), Wi = Math.floor(Wb), fracW = Wb - Wi;
      const fm = k => F[k - P.c + cd] || null;
      const A = new THREE.Matrix4(), B = new THREE.Matrix4();
      for (let k = 0; k < N; k++) {
        const u = k - P.c, au = Math.abs(u);
        if (au <= Wi && fm(k)) fr.copy(fm(k));
        else {
          const kb = P.c + Math.sign(u) * Wi;
          B.copy(fm(kb) || fm(P.c)); _m.makeTranslation(0, 0, (k - kb) * RISE); B.multiply(_m); _m.makeRotationZ(TW * (k - kb)); B.multiply(_m);
          if (au === Wi + 1 && fm(k)) { A.copy(fm(k)); blendMatrix(fr, B, A, fracW); } else fr.copy(B);
        }
        setNuc(M.S1[k], fr); setNuc(M.S2[k], fr); M.S1[k].pair.on = true;
      }
    } else for (let k = 0; k < N; k++) {
      const th = (k - P.c) * RISE / P.L;
      if (Math.abs(th) <= W) at(th);
      else { const tb = Math.sign(th) * W; at(tb); pos.addScaledVector(T, (th - tb) * P.L); }
      basisFrame(fr, pos, X, Nn, T, k);
      setNuc(M.S1[k], fr); setNuc(M.S2[k], fr); M.S1[k].pair.on = true;
    }
    const g = P.prot.oct; g.show(true);
    setPose(g, V3(0, lerp(95, 0, ease((p - .04) / .26)), 0), V3(1, 0, 0), V3(0, 1, 0));
    stripMarks((b, n, k) => { b.classList.toggle('site', W > 0 && Math.abs((k - P.c) * RISE / P.L) <= W); });
  },
};

