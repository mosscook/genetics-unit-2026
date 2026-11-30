// ---------- picking ----------
let downAt = null;
canvas.addEventListener('pointerdown', e => { downAt = { x: e.clientX, y: e.clientY, t: performance.now() }; });
canvas.addEventListener('pointerup', e => {
  if (!downAt) return;
  const moved = Math.hypot(e.clientX - downAt.x, e.clientY - downAt.y);
  const quick = performance.now() - downAt.t < 450; downAt = null;
  if (moved > 6 || !quick) return;
  const r = canvas.getBoundingClientRect();
  const px = e.clientX - r.left, py = e.clientY - r.top;
  root.updateMatrixWorld();
  let best = null, bestScore = 1e9;
  M.nucs.forEach(n => {
    if (!n.on) return;
    const def = DEFS[n.key];
    [def.baseC, def.sugarC].forEach(lc => {
      _v1.copy(lc).applyMatrix4(n.matrix).applyMatrix4(root.matrixWorld);
      const depth = _v1.distanceTo(camera.position);
      _v1.project(camera);
      const sx = (_v1.x + 1) / 2 * r.width, sy = (1 - _v1.y) / 2 * r.height;
      const d = Math.hypot(sx - px, sy - py);
      const tol = Math.max(14, 900 / depth * 6);
      if (d < tol) { const score = depth + d * 2; if (score < bestScore) { bestScore = score; best = n; } }
    });
  });
  // protein atoms (see-through proteins are skipped so taps reach the DNA inside them)
  let pbest = null, pscore = 1e9;
  PVIEWS.forEach(pv => {
    if (!pv.P || !pv.content || pv.opts.ghost) return;
    for (let o = pv.group; o; o = o.parent) if (!o.visible) return;
    pv.group.updateMatrixWorld();
    const mw = pv.group.matrixWorld, inc = pv.content.userData.inc, pos = pv.P.pos;
    for (let i = 0; i < inc.length; i++) {
      const a = inc[i]; _v1.set(pos[3 * a], pos[3 * a + 1], pos[3 * a + 2]).applyMatrix4(mw);
      const depth = _v1.distanceTo(camera.position); _v1.project(camera);
      if (_v1.z > 1) continue;
      const d = Math.hypot((_v1.x + 1) / 2 * r.width - px, (1 - _v1.y) / 2 * r.height - py);
      if (d < 10) { const score = depth + d * 2; if (score < pscore) { pscore = score; pbest = { pv, ri: pv.P.atomRes[a] }; } }
    }
  });
  if (pbest && pscore < bestScore) selectProt(pbest.pv, pbest.ri);
  else select(best);
});
function clearPsel() { if (state.psel) { state.psel.pv.setSel(null); state.psel = null; } document.querySelectorAll('.mr.sel').forEach(b => b.classList.remove('sel')); }
function selectProt(pv, ri) {
  select(null);
  state.psel = { pv, ri }; pv.setSel(ri);
  const P = pv.P, r = P.res[ri], ch = P.chains[r.ci], counts = {};
  for (let a = r.start; a < r.start + r.n; a++) counts[P.el[a]] = (counts[P.el[a]] || 0) + 1;
  const atoms = ['C', 'N', 'O', 'S', 'P'].filter(e => counts[e]).map(e => `${counts[e]} ${ENAME[e]}`).join(', ');
  let title, items;
  if (ch.kind === 'p') {
    const one = AA3TO1[r.resn] || 'X';
    title = `${AA_FULL[one] ? AA_FULL[one][0].toUpperCase() + AA_FULL[one].slice(1) : r.resn} (${AA3[one] || r.resn})`;
    items = [`Amino acid ${r.resi} of chain ${ch.id} · ${P.info.name}`, 'Built like every amino acid: a backbone (N–C–C) plus a side chain that makes it different',
      `Its atoms here: ${atoms}`];
    $('pickDot').style.background = hex(chainColor(P, r.ci));
  } else {
    const b = NUC3TO1[r.resn] || 'A';
    title = `${BASE_INFO[b][0]} (${b})`;
    items = [`${ch.kind === 'r' ? 'RNA' : 'DNA'} nucleotide ${r.resi} of chain ${ch.id} · ${P.info.name}`, ch.kind === 'r' ? 'Phosphate + ribose sugar + base' : 'Phosphate + deoxyribose sugar + base', `Its atoms here: ${atoms}`];
    $('pickDot').style.background = hex(COL.base[b]);
  }
  $('pickTitle').textContent = title;
  $('pickList').innerHTML = items.map(t => `<li>${t}</li>`).join('');
  $('pickCard').hidden = false;
  const mr = stripEl.querySelector(`.mr[data-r="${ri}"]`);
  if (mr) { mr.classList.add('sel'); mr.scrollIntoView({ block: 'nearest', inline: 'center', behavior: 'smooth' }); }
}
function select(n) {
  clearPsel();
  state.sel = n; colorsDirty = true; touch();
  const card = document.getElementById('pickCard');
  document.querySelectorAll('.sb.sel').forEach(b => b.classList.remove('sel'));
  if (!n) { card.hidden = true; return; }
  const b = n.base, info = BASE_INFO[b];
  document.getElementById('pickDot').style.background = hex(COL.base[b]);
  document.getElementById('pickTitle').textContent = `${info[0]} (${b})`;
  const strandName = { S1: 'Strand 1', S2: 'Strand 2', N1: 'New strand (leading)', N2: 'New strand (lagging)', RNA: 'Messenger RNA' }[n.strand];
  const dirTxt = n.strand === 'S1' || n.strand === 'N1' || n.strand === 'RNA' ? 'reads 5′→3′ left to right' : 'reads 5′→3′ right to left';
  const partner = n.pair ? (n.pair.a === n ? n.pair.b : n.pair.a) : null;
  const items = [
    `${info[1][0].toUpperCase() + info[1].slice(1)}: ${info[2]}`,
    `${strandName} · position ${n.k + 1} of ${M.N} (${dirTxt})`,
  ];
  if (n.allele) items.unshift(`${ALLELES[n.allele].long} (${ALLELES[n.allele].name})${state.proc ? '' : ` · codon ${Math.floor(n.k / 3) + 1}`}`);
  if (n.primer) items.push('Part of an RNA primer laid down by primase');
  if (partner) items.push(`Pairs with ${BASE_INFO[partner.base][0]} (${partner.base}) · ${PURINE[b] ? (b === 'G' ? 3 : 2) : (b === 'C' ? 3 : 2)} hydrogen bonds`);
  items.push(DEFS[n.key].isRNA ? 'RNA nucleotide: phosphate + ribose sugar (with an extra –OH) + base' : 'Nucleotide: phosphate + deoxyribose sugar + base');
  document.getElementById('pickList').innerHTML = items.map(t => `<li>${t}</li>`).join('');
  card.hidden = false;
  const sb = document.querySelector(`.sb[data-n="${n.id}"]`);
  if (sb) { sb.classList.add('sel'); sb.scrollIntoView({ block: 'nearest', inline: 'center', behavior: 'smooth' }); }
}
document.getElementById('pickClose').addEventListener('click', () => select(null));

// ---------- sequence strip ----------
const stripEl = document.getElementById('strip');
const CELL = 18;
function renderStrip() {
  if (state.proc && state.proc.def.strip) return state.proc.def.strip(state.proc);
  if (M.kind === 'alleles') return renderAlleleStrip();
  if (M.kind === 'mol') return renderMolStrip();
  const N = M.N, P = state.proc;
  const cols = stripCols(62, 28);
  let html = `<div class="sgrid" style="grid-template-columns:${cols}">`;
  const row = (label, nucs, endL, endR, rowIdx) => {
    html += `<div class="lbl" style="grid-row:${rowIdx};grid-column:1">${label} ${endL}</div>`;
    nucs.forEach((n, k) => { html += `<button type="button" class="sb ${n.base}" style="grid-row:${rowIdx};grid-column:${k + 2}" data-n="${n.id}" data-k="${k}" aria-label="${BASE_INFO[n.base][0]} ${k + 1}">${n.base}</button>`; });
    html += `<div class="lbl r" style="grid-row:${rowIdx};grid-column:${N + 2}">${endR}</div>`;
  };
  row('strand 1', M.S1, '5′', '3′', 1);
  row('strand 2', M.S2, '3′', '5′', 2);
  if (P && P.id === 'transcribe') {
    html += `<div class="lbl" style="grid-row:3;grid-column:1">mRNA 5′</div><div id="rnaCells" style="display:contents"></div>`;
    html += `<div class="lbl" style="grid-row:4;grid-column:1">protein</div><div id="aaCells" style="display:contents"></div>`;
  }
  html += '</div>';
  stripEl.innerHTML = html;
  if (state.sel) { const sb = stripEl.querySelector(`.sb[data-n="${state.sel.id}"]`); if (sb) sb.classList.add('sel'); }
}
function renderMolStrip() {
  const pv = state.molPV;
  if (!pv || !pv.P) { stripEl.innerHTML = `<p class="hint">${pv && pv.failed ? 'Structure unavailable.' : 'Loading structure…'}</p>`; return; }
  const P = pv.P, hl = new Set(pv.opts.hl || []);
  let h = '<div class="mstrip">';
  P.chains.slice(0, 14).forEach((c, ci) => {
    const kind = c.kind === 'p' ? 'protein' : c.kind === 'r' ? 'RNA' : 'DNA', r0 = P.chainRes[ci][0];
    h += `<div class="mrow"><span class="lbl">${c.id} · ${kind} · ${c.res.length}</span><span>`;
    for (let k = 0; k < c.seq.length; k++) h += `<span class="mr ${c.kind === 'p' ? 'aa1' : c.seq[k]}${hl.has(r0 + k) ? ' hl' : ''}" data-r="${r0 + k}">${c.seq[k]}</span>`;
    h += '</span></div>';
  });
  stripEl.innerHTML = h + '</div>';
  const first = stripEl.querySelector('.mr.hl'); if (first) first.scrollIntoView({ block: 'nearest', inline: 'center' });
}
function renderAlleleStrip() {
  const N = M.N, nc = Math.floor(N / 3), edit = state.view === 'mutate';
  let html = `<div class="sgrid" style="grid-template-columns:${stripCols(104, 28)}">`;
  html += '<div class="lbl" style="grid-row:1;grid-column:1">codon</div>';
  for (let c = 0; c < nc; c++) html += `<span class="cnum" style="${gm(c * 3)}grid-row:1;grid-column:${c * 3 + 2} / span 3">${c + 1}</span>`;
  let r = 1;
  M.dups.forEach((d, di) => {
    r++;
    html += `<div class="lbl" style="grid-row:${r};grid-column:1">${ALLELES[d.key].name} DNA 5′</div>`;
    d.S1.forEach((n, k) => {
      const ed = edit && di === 1;
      html += `<button type="button" class="sb ${n.base}${M.diffs.includes(k) ? ' diff' : ''}${ed ? ' edit' : ''}" style="grid-row:${r};grid-column:${k + 2}" data-n="${n.id}" data-k="${k}"${ed ? ` data-edit="${k}"` : ''} aria-label="${ALLELES[d.key].name} letter ${k + 1}, ${BASE_INFO[n.base][0]}${ed ? ', tap to change' : ''}">${n.base}</button>`;
    });
    html += `<div class="lbl r" style="grid-row:${r};grid-column:${N + 2}">3′</div>`;
  });
  const prots = M.dups.map(d => codonsOf(d.seq));
  M.dups.forEach((d, di) => {
    r++;
    html += `<div class="lbl" style="grid-row:${r};grid-column:1">${ALLELES[d.key].name} protein</div>`;
    let stopped = false;
    prots[di].forEach((c, ci) => {
      let cls = 'aa', txt;
      if (stopped) { cls += ' none'; txt = '–'; }
      else {
        if (c.aa === '*') { cls += ' stop'; txt = 'STOP'; stopped = true; } else txt = `${c.aa}<small>${AA3[c.aa]}</small>`;
        const o = prots[di ? 0 : 1][ci]; if (o && o.aa !== c.aa) cls += ' diff';
      }
      html += `<span class="${cls}" style="${gm(ci * 3)}grid-row:${r};grid-column:${ci * 3 + 2} / span 3">${txt}</span>`;
    });
  });
  stripEl.innerHTML = html + '</div>';
}
stripEl.addEventListener('click', e => {
  const mr = e.target.closest('.mr');
  if (mr && state.molPV && state.molPV.P) { selectProt(state.molPV, +mr.dataset.r); return; }
  const b = e.target.closest('.sb'); if (!b) return;
  if (b.dataset.edit !== undefined) { mutateAt(+b.dataset.edit); return; }
  const n = M.nucs[+b.dataset.n]; if (n) select(state.sel === n ? null : n);
});
function stripMarks(fn) {
  stripEl.querySelectorAll('.sb').forEach(b => { const n = M.nucs[+b.dataset.n]; fn(b, n, +b.dataset.k); });
}

