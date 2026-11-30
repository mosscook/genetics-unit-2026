// ---------- UI: panel ----------
const $ = id => document.getElementById(id);
function segInit(id, key, onChange) {
  const seg = $(id);
  seg.addEventListener('click', e => {
    const b = e.target.closest('button'); if (!b || b.disabled) return;
    setSeg(id, b.dataset.v); onChange(b.dataset.v);
  });
}
function setSeg(id, v) { $(id).querySelectorAll('button').forEach(b => b.setAttribute('aria-pressed', String(b.dataset.v === v))); }

segInit('srcSeg', 'source', v => { state.source = v; leaveView(); $('buildBox').hidden = v !== 'build'; if (state.proc) exitProc(); else rebuild(); });
segInit('styleSeg', 'style', v => {
  state.style = v;
  if (v === 'cartoon' && state.scheme === 'element') { state.scheme = 'base'; setSeg('schemeSeg', 'base'); }
  $('schemeSeg').querySelector('[data-v="element"]').disabled = v === 'cartoon';
  restyle(); updateLegend();
});
segInit('schemeSeg', 'scheme', v => { state.scheme = v; restyle(); updateLegend(); });
segInit('qualSeg', 'quality', v => setQuality(v, false));

$('tgHb').addEventListener('change', e => { state.hb = e.target.checked; touch(); });
$('tgLbl').addEventListener('change', e => { state.labels = e.target.checked; if (!state.proc) lookTags(); dirty = true; });
$('tgAxis').addEventListener('change', e => { state.axis = e.target.checked; touch(); });
$('tgSpin').addEventListener('change', e => { state.spin = e.target.checked; if (!state.spin) dirty = true; });
$('tgSpin').checked = state.spin;
// Spin is the only thing that forces a redraw every frame; everything else draws on demand.
function refitKeepDir() {
  const sp = modelSphere(), dir = _v3.subVectors(camera.position, controls.target).normalize();
  controls.target.copy(sp.c); camera.position.copy(sp.c).addScaledVector(dir, fitDist(sp.r)); camera.lookAt(sp.c); controls.update();
}
$('codonGap').addEventListener('input', e => {
  state.codonGap = +e.target.value;
  $('codonGapOut').textContent = state.codonGap ? `+${state.codonGap} Å` : 'Off';
  renderStrip();
  if (state.proc) { state.proc.shown = -1; applyProc(); return; }
  if (M.kind === 'ideal') layoutStraight(); else if (M.kind === 'alleles') layoutAlleles(); else if (M.kind === 'crystal') layoutCrystal(); else return;
  lookTags(); refitKeepDir(); touch();
});
segInit('protSeg', 'protMode', v => {
  state.protMode = v;
  PVIEWS.forEach(pv => pv.refresh());
  if (state.proc) { state.proc.proteins.forEach(pg => pg.show && pg.show(pg.want)); applyProc(); }
});
$('resetView').addEventListener('click', () => { frameView(true); if (state.proc) autoFrame = true; });

function updateLegend() {
  const L = $('legend');
  const sw = (c, t) => `<span><i style="background:${hex(c)}"></i>${t}</span>`;
  let h = '';
  if (state.scheme === 'base') h = sw(COL.base.A, 'A adenine') + sw(COL.base.T, 'T thymine') + sw(COL.base.G, 'G guanine') + sw(COL.base.C, 'C cytosine') + sw(COL.base.U, 'U uracil (RNA)') + sw(COL.neutral, 'backbone');
  if (state.scheme === 'element') h = sw(COL.elem.C, 'carbon') + sw(COL.elem.N, 'nitrogen') + sw(COL.elem.O, 'oxygen') + sw(COL.elem.P, 'phosphorus') + sw(COL.elem.S, 'sulfur (proteins)');
  if (state.scheme === 'strand') h = sw(COL.strand.S1, 'strand 1') + sw(COL.strand.S2, 'strand 2') + sw(COL.strand.N1, 'new DNA') + sw(COL.strand.RNA, 'RNA') + sw(COL.strand.primer, 'RNA primer');
  if (state.scheme === 'part') h = sw(COL.part.phosphate, 'phosphate') + sw(COL.part.sugar, 'sugar · protein backbone') + sw(COL.part.base, 'base · amino-acid side chain');
  L.innerHTML = h + (state.scheme === 'base' ? '<span class="hint">Sequencer colors. Proteins keep their own colors.</span>' : '');
}

const seqInput = $('seqInput');
seqInput.value = state.seq;
function cleanSeq(s) { return s.toUpperCase().replace(/[^A-Z]/g, ''); }
function validateSeq() {
  const s = cleanSeq(seqInput.value); const bad = s.replace(/[ACGT]/g, '');
  const msg = $('seqMsg');
  if (bad) { msg.textContent = `Only A, C, G and T are allowed (found ${[...new Set(bad)].join(', ')}).`; msg.className = 'hint err'; return null; }
  if (s.length < 6 || s.length > 60) { msg.textContent = `Use 6 to 60 letters (you have ${s.length}).`; msg.className = 'hint err'; return null; }
  msg.className = 'hint';
  msg.textContent = `${s.length} base pairs · strand 2 is built automatically (A↔T, G↔C)` + (s.includes('GAATTC') ? ' · has an EcoRI site' : '');
  return s;
}
let seqTimer = null;
seqInput.addEventListener('input', () => {
  clearTimeout(seqTimer);
  seqTimer = setTimeout(() => { const s = validateSeq(); if (s && s !== state.seq) { state.seq = s; leaveView(); if (state.proc) exitProc(); else rebuild(); } }, 350);
});
document.querySelectorAll('[data-preset]').forEach(b => b.addEventListener('click', () => {
  let s = PRESETS[b.dataset.preset];
  if (b.dataset.preset === 'rand') s = Array.from({ length: 30 }, () => 'ACGT'[Math.floor(Math.random() * 4)]).join('');
  seqInput.value = s; state.seq = s; validateSeq(); leaveView(); if (state.proc) exitProc(); else rebuild();
}));

// tabs
const TABS = ['learn', 'look', 'proc', 'cast', 'code'];
document.querySelectorAll('.tab').forEach(t => t.addEventListener('click', () => showTab(t.id.slice(2))));
function showTab(name) { TABS.forEach(n => { $('t-' + n).setAttribute('aria-selected', String(n === name)); $('p-' + n).hidden = n !== name; }); setCodeOpen(name === 'code'); }

function updateFacts() {
  const atoms = M.nucs.reduce((s, n) => s + DEFS[n.key].atoms.length, 0);
  const F = $('facts');
  if (M.kind === 'mol') {
    const I = PDB_INFO[state.molId] || { name: state.molId }, P = state.molPV && state.molPV.P;
    $('structLabel').textContent = `${I.name} · PDB ${state.molId}${P ? ' · ' + P.n.toLocaleString() + ' atoms' : ''}`;
    F.innerHTML = `<b>${I.name}</b><span>${I.note || ''}</span><span class="cite">Atom positions from the Protein Data Bank, entry ${state.molId}. <a href="https://www.rcsb.org/structure/${state.molId}" target="_blank" rel="noopener">PDB ${state.molId}</a></span>`;
    return;
  }
  if (M.kind === 'alleles') {
    $('structLabel').textContent = `Lesson ${state.lesson} · ${VIEW_DEFS[state.view].title} · HBB gene`;
    F.innerHTML = `<b>The hemoglobin gene (HBB)</b>
      <span>HBB holds the instructions for beta-globin, part of the hemoglobin that carries oxygen in red blood cells. It sits on chromosome 11.</span>
      <dl><dt>Shown</dt><dd>Coding letters 1–${M.N} of 444</dd><dt>Codons</dt><dd>1–${M.N / 3} of 148 (147 amino acids + stop)</dd><dt>Atoms</dt><dd>${atoms} (two DNA molecules)</dd></dl>
      <span class="cite">Sequence: NCBI NM_000518. Sickle cell change: c.20A&gt;T (rs334). Hemoglobin C: c.19G&gt;A.</span>`;
    return;
  }
  if (M.kind === 'crystal') {
    $('structLabel').textContent = 'PDB 1BNA · B-DNA dodecamer, X-ray 1.9 Å';
    F.innerHTML = `<b>Measured, not drawn</b>
      <span>These are the real atom positions of the first full turn of DNA ever solved, by X-ray crystallography (Drew &amp; Dickerson, 1981).</span>
      <dl><dt>Base pairs</dt><dd>12 · CGCGAATTCGCG</dd><dt>Atoms</dt><dd>${atoms} (hydrogens aren't seen by X-rays)</dd>
      <dt>Twist</dt><dd>${D.crystalTwist}° per base pair (average)</dd><dt>Rise</dt><dd>${D.crystalRise} Å per base pair</dd><dt>Width</dt><dd>about 20 Å (2 nm)</dd></dl>
      <span class="cite">The middle GAATTC is the site EcoRI cuts. <a href="https://www.rcsb.org/structure/1BNA" target="_blank" rel="noopener">PDB 1BNA</a></span>`;
  } else {
    $('structLabel').textContent = `Ideal B-DNA · ${M.N} base pairs`;
    F.innerHTML = `<b>Built from your sequence</b>
      <span>Each nucleotide is the average backbone measured in 1BNA plus standard base shapes, stacked like textbook B-DNA.</span>
      <dl><dt>Base pairs</dt><dd>${M.N}</dd><dt>Atoms</dt><dd>${atoms} (no hydrogens)</dd>
      <dt>Twist</dt><dd>36° per base pair (10 per turn)</dd><dt>Rise</dt><dd>3.38 Å per base pair</dd><dt>One turn</dt><dd>33.8 Å long</dd></dl>
      <span class="cite">DNA in a cell averages about 10.5 base pairs per turn. Base geometry: Olson et al., J Mol Biol 2001.</span>`;
  }
}

// ---------- rebuild for look mode ----------
function rebuild(keepCam) {
  clearPsel(); state.sel = null; $('pickCard').hidden = true;
  if (state.molPV) { state.molPV.dispose(); state.molPV = null; }
  if (state.view) buildView();
  else if (state.source === 'crystal') buildCrystal(); else buildIdeal(state.seq);
  createMeshes();
  if (state.view === 'mol') {
    const pv = state.molPV = new ProtView(state.molId, { chains: 'all', always: true, hlSpec: state.molHL,
      onLoad: () => { if (state.molPV !== pv) return; renderStrip(); updateFacts(); lookTags(); frameView(true); renderMolInfo(); },
      onFail: () => { if (state.molPV === pv) { renderStrip(); renderMolInfo(); } } });
  }
  renderStrip(); updateFacts(); lookTags(); if (!keepCam) frameView(true); updateProcHint(); renderViewPanel(); renderMolInfo();
}
function openMol(id, hl, back) {
  if (state.proc) endProcUI();
  state.view = 'mol'; state.molId = id; state.molHL = hl || null; state.molBack = back || null;
  if (state.style === 'cartoon') { if (state.scheme === 'element') { state.scheme = 'strand'; setSeg('schemeSeg', 'strand'); } }
  else if (state.scheme !== 'element') { state.scheme = 'element'; setSeg('schemeSeg', 'element'); }
  updateLegend(); setSeg('srcSeg', '');
  rebuild();
}
function molInfoHTML() {
  const id = state.molId, I = PDB_INFO[id] || { name: id, note: '' }, pv = state.molPV;
  if (!pv || !pv.P) return `<div class="box"><h4>${I.name} · PDB ${id}</h4><p>${pv && pv.failed ? 'This structure couldn\u2019t be loaded. Check your connection and try again.' : 'Loading the structure…'}</p></div>`;
  const P = pv.P, cp = P.j.counts.protein || {}, cn = P.j.counts.nucleic || {};
  const tot = o => Object.values(o).reduce((a, b) => a + b, 0), tp = tot(cp), tn = tot(cn);
  const pct = (c, t) => !t ? '' : `<small>${c && c / t < .01 ? '<1' : Math.round(c / t * 100)}%</small>`;
  const rows = ['C', 'N', 'O', 'S', 'P'].map(e => `<tr><td><i style="background:${hex(COL.elem[e])}"></i>${ENAME[e]}</td><td>${(cp[e] || 0).toLocaleString()}${pct(cp[e] || 0, tp)}</td><td>${tn ? (cn[e] || 0).toLocaleString() : '–'}${pct(cn[e] || 0, tn)}</td></tr>`).join('');
  const pc = P.chains.filter(c => c.kind === 'p'), nc = P.chains.filter(c => c.kind !== 'p');
  const nAA = pc.reduce((s, c) => s + c.res.length, 0), nNt = nc.reduce((s, c) => s + c.res.length, 0);
  let h = `<div class="box"><h4>${I.name} · PDB ${id}</h4><p>${I.note}. ${nAA.toLocaleString()} amino acids in ${pc.length} protein chain${pc.length === 1 ? '' : 's'}${nNt ? ` and ${nNt} nucleotides of ${nc.some(c => c.kind === 'r') ? 'DNA and RNA' : 'DNA'}` : ''}: ${P.n.toLocaleString()} atoms in all.</p>
    <table class="etable"><thead><tr><th>Atoms</th><th>Protein</th><th>DNA / RNA</th></tr></thead><tbody>${rows}</tbody></table>
    <p>Proteins and DNA are built the same way: long chains of small repeating units. DNA uses 4 kinds of nucleotides. Proteins use 20 kinds of amino acids. Each unit has a backbone part that links the chain and a side part that makes it different.</p>
    <div class="row"><button class="chip" type="button" data-scheme="element">Color by atom</button><button class="chip" type="button" data-scheme="part">Color backbone vs. side parts</button><button class="chip" type="button" data-style="cartoon">Show as ribbons</button></div>
    <p class="cite">Tap any amino acid or base to identify it. Hydrogen atoms aren\u2019t in X-ray models. <a href="https://www.rcsb.org/structure/${id}" target="_blank" rel="noopener">Open PDB ${id}</a></p></div>`;
  if (id === '4HHB' && state.molHL) h += `<div class="box"><h4>Position 6 of each β chain</h4><p>Highlighted in gold: glutamic acid at position 6 of both β chains, on the outside of the protein. In HbS it becomes valine, which makes a sticky patch. When oxygen is low, the patch fits into a pocket on a neighboring hemoglobin, and the molecules link into long fibers.</p>${state.molBack ? '<div class="row"><button class="chip" type="button" data-act="back">Back to the allele comparison</button></div>' : ''}</div>`;
  return h;
}
function renderMolInfo() {
  const el = $('molInfo'); if (!el) return;
  el.innerHTML = state.view === 'mol' ? molInfoHTML() : '';
  if (state.view === 'mol') renderViewPanel();
}
document.addEventListener('click', e => {
  const b = e.target.closest('[data-scheme], [data-style]'); if (!b || !b.closest('.box')) return;
  if (b.dataset.style) { state.style = b.dataset.style; setSeg('styleSeg', state.style); if (state.scheme === 'element') { state.scheme = 'strand'; setSeg('schemeSeg', 'strand'); } $('schemeSeg').querySelector('[data-v="element"]').disabled = true; }
  if (b.dataset.scheme) { state.scheme = b.dataset.scheme; setSeg('schemeSeg', state.scheme); if (state.style === 'cartoon' && state.scheme === 'element') { state.style = 'ball'; setSeg('styleSeg', 'ball'); } $('schemeSeg').querySelector('[data-v="element"]').disabled = state.style === 'cartoon'; }
  updateLegend(); restyle();
});
function updateProcHint() {
  $('procHint').textContent = state.source === 'crystal'
    ? 'Processes run on the sequence builder (now ' + state.seq.length + ' base pairs, a short gene), not the 12-base-pair crystal.'
    : 'Processes run on your sequence (' + state.seq.length + ' base pairs).';
}

