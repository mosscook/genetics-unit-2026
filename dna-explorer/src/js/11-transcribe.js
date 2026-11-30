// Transcription ------------------------------------------------------------
PROCS.transcribe = {
  title: 'Transcription', duration: 34, scheme: 'strand',
  setup(P) {
    buildIdeal(state.seq);
    const N = M.N;
    P.R = [];
    for (let k = 0; k < N; k++) { const b = RNA_OF[M.seq[k]]; P.R.push(addNuc({ strand: 'RNA', base: b, key: 'r' + b, k })); }
    for (let k = 0; k < N; k++) { if (k + 1 < N) addLink(P.R[k], P.R[k + 1]); P.R[k].pair = addPair(P.R[k], M.S2[k]); }
    P.qEnd = N - 1 + 16;
    P.prot = { rnap: protein('RNA polymerase', 0x46d1c6, shapes.rnap, V3(0, 26, 0), '1I6H', { ghost: true, blobOffset: V3(-3 * RISE, 2, 0), labelReal: V3(0, 78, 0) }) };
    P.proteins = Object.values(P.prot);
    const pOf = q => (q + 6) / (P.qEnd + 6);
    // translation readout
    const mrna = M.seq.replace(/T/g, 'U');
    P.mrna = mrna; P.start = mrna.indexOf('AUG');
    P.protein = translate(mrna, P.start);
    P.steps = [
      [0, 'RNA polymerase grabs the DNA and pries open a bubble about 12 base pairs long.'],
      [pOf(1), 'It reads strand 2 (the template) and links matching RNA nucleotides: A pairs with U, because RNA uses U instead of T. C pairs with G.'],
      [pOf(9), 'The new RNA peels away, and the DNA zips back together behind the polymerase.'],
      [pOf(N + 1), P.start >= 0 && P.protein[P.protein.length - 1] !== '*'
        ? `Done. A ribosome reads this RNA one codon at a time from AUG: ${P.protein.join('')}… This stretch has no stop codon, so the real protein keeps going.`
        : P.start >= 0
        ? `Done. A ribosome reads this messenger RNA one codon (three letters) at a time, starting at AUG. In one-letter code the protein is ${P.protein.filter(a => a !== '*').join('')}.`
        : 'Done. This RNA has no AUG start codon, so a ribosome would not make a protein from it. Try the GENETICS gene preset.'],
    ];
  },
  apply(P, p) {
    const N = M.N, q = -6 + p * (P.qEnd + 6);
    const fr = new THREE.Matrix4(), hy = new THREE.Matrix4(), ex = new THREE.Matrix4();
    const X = new THREE.Vector3(), Y = new THREE.Vector3(), Z = new THREE.Vector3(), pos = new THREE.Vector3();
    const anchorX = (q - 8 - (N - 1) / 2) * RISE;
    for (let k = 0; k < N; k++) {
      const u = k - q;
      const delta = 7 * smooth(-11.5, -9, u) * (1 - smooth(1.5, 3.5, u));
      straightFrame(fr, k);
      setNuc(M.S1[k], fr, 1.4 * delta);
      setNuc(M.S2[k], fr, -.3 * delta);
      M.S1[k].pair.on = delta < .8;
      const r = P.R[k], age = q - k;
      if (age < 0) { r.on = false; r.pair.on = false; continue; }
      setNuc(r, fr, -.3 * delta); hy.copy(r.matrix);
      if (age > 8) {
        const e = age - 8;
        const ex7 = Math.exp(-e / 7);
        pos.set(anchorX - 4.6 * e + 11.9 * (1 - ex7), 13 + 30.1 * (1 - ex7) + e, 5 + 3 * Math.sin(e * .45));
        Z.set(4.6 - 1.7 * ex7, -(4.3 * ex7 + 1), -1.35 * Math.cos(e * .45)).normalize();
        X.set(0, 0, -1).addScaledVector(Z, -Z.z).normalize(); Y.crossVectors(Z, X);
        basisFrame(ex, pos, X, Y, Z, k); _m.makeTranslation(-TPL_C.x, -TPL_C.y, 0); ex.multiply(_m);
        const t = smooth(0, 1.8, e);
        blendMatrix(r.matrix, hy, ex, t);
      }
      flyIn(r, age);
      r.pair.on = age >= 1 && age < 8.5;
    }
    const g = P.prot.rnap;
    g.show(q > -5.5 && q < N + 6);
    setPose(g, V3((q - (N - 1) / 2) * RISE, 0, 0), V3(1, 0, 0), V3(0, 1, 0));
    const kq = Math.floor(q);
    stripMarks((b, n, k) => { b.classList.toggle('cur', k === kq && n.strand === 'S2'); });
    // mRNA + protein rows
    const made = clamp(kq + 1, 0, N);
    if (made !== P.shown) {
      P.shown = made;
      const rc = $('rnaCells'), ac = $('aaCells');
      if (rc) {
        let h = '';
        for (let k = 0; k < made; k++) h += `<span class="sb ${P.mrna[k]}" style="grid-row:3;grid-column:${k + 2}">${P.mrna[k]}</span>`;
        rc.innerHTML = h;
        let a = '';
        if (P.start >= 0) for (let c = 0; P.start + c * 3 + 2 < made; c++) {
          const aa = P.protein[c]; if (aa === undefined) break;
          a += `<span class="aa${aa === '*' ? ' stop' : ''}" style="${gm(P.start + c * 3)}grid-row:4;grid-column:${P.start + c * 3 + 2} / span 3">${aa === '*' ? 'STOP' : aa}<small>${aa === '*' ? '' : AA3[aa]}</small></span>`;
          if (aa === '*') break;
        }
        ac.innerHTML = a;
      }
    }
  },
};
function translate(mrna, start) {
  const out = []; if (start < 0) return out;
  const I = { U: 0, C: 1, A: 2, G: 3 };
  for (let i = start; i + 2 < mrna.length; i += 3) { const aa = CODE[I[mrna[i]] * 16 + I[mrna[i + 1]] * 4 + I[mrna[i + 2]]]; out.push(aa); if (aa === '*') break; }
  return out;
}
const _qa = new THREE.Quaternion(), _qb = new THREE.Quaternion(), _pa2 = new THREE.Vector3(), _pb2 = new THREE.Vector3(), _sa = new THREE.Vector3();
function blendMatrix(out, A, B, t) {
  A.decompose(_pa2, _qa, _sa); B.decompose(_pb2, _qb, _sa);
  _qa.slerp(_qb, t); _pa2.lerp(_pb2, t);
  out.compose(_pa2, _qa, _sa.set(1, 1, 1));
  return out;
}

