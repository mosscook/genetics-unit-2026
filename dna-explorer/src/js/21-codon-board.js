// ---------- genetic code board (Codons tab) ----------
// A 2D board over the 3D view: the codon wheel, the textbook table, two-letter patterns, and a lookup by amino acid.
// Letters are mRNA (U for T). aaOf() reads U because CI maps U like T.
const RNA4 = 'UCAG';
const CODONS = [];
for (const a of RNA4) for (const b of RNA4) for (const c of RNA4) CODONS.push(a + b + c);
const CHEM = { G: 'oily', A: 'oily', V: 'oily', L: 'oily', I: 'oily', M: 'oily', F: 'oily', W: 'oily', P: 'oily',
  S: 'polar', T: 'polar', C: 'polar', Y: 'polar', N: 'polar', Q: 'polar', K: 'plus', R: 'plus', H: 'plus', D: 'minus', E: 'minus', '*': 'stop' };
const CHEM_INFO = {
  oily: { name: 'Oily', long: 'Oily (avoids water)', dark: '#e0b354', paper: '#f3dc9f' },
  polar: { name: 'Water-loving', long: 'Water-loving', dark: '#4fd6c2', paper: '#bdeee5' },
  plus: { name: 'Charged +', long: 'Charged + (basic)', dark: '#6aa7ff', paper: '#cfe0ff' },
  minus: { name: 'Charged −', long: 'Charged − (acidic)', dark: '#ff6b8a', paper: '#ffd1db' },
  stop: { name: 'Stop', long: 'Stop signal', dark: '#8d97a8', paper: '#e1e4e9' },
};
const BASE_DARK = { A: '#3fbf6f', C: '#4a8cff', G: '#f2b632', U: '#d77bff' };
const BASE_PAPER = { A: '#1d8a48', C: '#2259c9', G: '#946500', U: '#9036c4' };
const codonsFor = a => CODONS.filter(c => aaOf(c) === a);
const aaLabel = a => a === '*' ? 'Stop' : AA_FULL[a][0].toUpperCase() + AA_FULL[a].slice(1);
const aaShort = a => a === '*' ? 'Stop' : AA3[a];
const colored = (c, chg) => `<span class="cc">${c.split('').map((x, i) => `<i class="${x}${i === chg ? ' cx' : ''}">${x}</i>`).join('')}</span>`;
const toDNA = c => c.replace(/U/g, 'T');
function shorthand(a) {   // Leu -> [['CU','any'], ['UU','A/G']]
  const by = {};
  codonsFor(a).forEach(c => (by[c.slice(0, 2)] = by[c.slice(0, 2)] || []).push(c[2]));
  return Object.entries(by).map(([p, t]) => [p, t.length === 4 ? 'any' : t.join('/')]);
}
const shortHTML = a => shorthand(a).map(([p, t]) => `<span class="sh">${p}<i>+ ${t}</i></span>`).join('');
// one-letter change effect: same amino acid, same chemistry group, different, or a stop
function effect(from, to) {
  const a = aaOf(from), b = aaOf(to);
  if (a === b) return 'same';
  if (b === '*') return 'stop';
  if (a === '*') return 'diff';
  return CHEM[a] === CHEM[b] ? 'similar' : 'diff';
}
const EFFECT = { same: 'Silent', similar: 'Similar', diff: 'Different', stop: 'Stop' };
const DEC_SRC = {
  gene: { name: 'GENETICS gene', seq: PRESETS.gene },
  hbb: { name: 'hemoglobin gene (HBB), first 60 letters', seq: HBB.long },
  hbs: { name: 'sickle cell allele (HbS), first 60 letters', seq: HBB.long.slice(0, 19) + 'T' + HBB.long.slice(20) },
};
const VARIANT_NOTE = { 'GAG>GUG': 'HbS', 'GAG>AAG': 'HbC' };
const CODE_ST = { open: false, view: 'wheel', labels: 'short', paper: false, sel: null, pat: null, src: 'gene', prevLabel: '' };
const CODE_HOW = {
  wheel: 'Read from the center out: 1st letter, 2nd letter, 3rd letter, then the amino acid on the rim. Tap any ring.',
  table: 'Row = 1st letter, column = 2nd letter, line inside the box = 3rd letter. This is the layout most textbooks use.',
  patterns: 'The same 64 codons grouped by their first two letters. Half of the boxes only need those two letters.',
  amino: 'The lookup flipped around: start from the amino acid. “GC + any” means GC followed by any letter.',
};

function selCodons(sel = CODE_ST.sel) {
  if (!sel) return null;
  if (sel.t === 'c') return new Set([sel.v]);
  if (sel.t === 'p') return new Set(CODONS.filter(c => c.startsWith(sel.v)));
  return new Set(codonsFor(sel.v));
}
function typoSet(c) {
  const out = [];
  for (let i = 0; i < 3; i++) for (const b of RNA4) if (b !== c[i]) out.push({ i, c: c.slice(0, i) + b + c.slice(i + 1) });
  return out;
}

// --- wheel (SVG string, also used for Copy) ---
const WR = { r1: 84, r2: 158, r3: 212, r4: 342 };
const hexA = a => Math.round(a * 255).toString(16).padStart(2, '0');
function wPt(r, a) { const t = a * Math.PI / 180; return [+(r * Math.sin(t)).toFixed(2), +(-r * Math.cos(t)).toFixed(2)]; }
function wArc(r0, r1, a0, a1) {
  const [x0, y0] = wPt(r1, a0), [x1, y1] = wPt(r1, a1);
  if (r0 === 0) return `M0 0L${x0} ${y0}A${r1} ${r1} 0 0 1 ${x1} ${y1}Z`;
  const [x2, y2] = wPt(r0, a1), [x3, y3] = wPt(r0, a0);
  return `M${x0} ${y0}A${r1} ${r1} 0 0 1 ${x1} ${y1}L${x2} ${y2}A${r0} ${r0} 0 0 0 ${x3} ${y3}Z`;
}
function wheelSVG(o) {
  const P = o.paper, col = P ? BASE_PAPER : BASE_DARK, on = o.sel ? selCodons(o.sel) : null;
  const ink = P ? '#14181f' : '#e9eef6', line = P ? '#ffffff' : '#0a111d';
  const hit = test => !on || [...on].some(test);
  const dim = h => on && !h ? ' opacity="0.22"' : '';
  const ctr = (r, a) => wPt(r, a).join(' ');
  let s = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="-350 -350 700 700" font-family="IBM Plex Sans, Segoe UI, Arial, sans-serif" role="img" aria-label="Codon wheel: read from the center out to find the amino acid for each mRNA codon">`;
  if (o.bg) s += `<rect x="-350" y="-350" width="700" height="700" fill="${P ? '#ffffff' : '#0a111d'}"/>`;
  else if (P) s += `<circle r="348" fill="#ffffff"/>`;
  [...RNA4].forEach((b, q) => {
    const a0 = q * 90, [x, y] = wPt(WR.r1 * .55, a0 + 45);
    s += `<g data-p="${b}"${dim(hit(c => c[0] === b))}><title>Codons starting with ${b}</title><path d="${wArc(0, WR.r1, a0, a0 + 90)}" fill="${col[b]}${hexA(P ? .16 : .2)}" stroke="${line}" stroke-width="2"/>`
      + `<text x="${x}" y="${y}" fill="${col[b]}" font-size="34" font-weight="700" text-anchor="middle" dominant-baseline="central">${b}</text></g>`;
  });
  let rim = '', marks = '';
  for (let q = 0; q < 4; q++) for (let k = 0; k < 4; k++) {
    const p = RNA4[q] + RNA4[k], a0 = q * 90 + k * 22.5, b2 = RNA4[k], [x, y] = wPt((WR.r1 + WR.r2) / 2, a0 + 11.25);
    s += `<g data-p="${p}"${dim(hit(c => c.startsWith(p)))}><title>Codons starting with ${p}</title><path d="${wArc(WR.r1, WR.r2, a0, a0 + 22.5)}" fill="${col[b2]}${hexA(P ? .12 : .14)}" stroke="${line}" stroke-width="1.6"/>`
      + `<text x="${x}" y="${y}" fill="${col[b2]}" font-size="24" font-weight="700" text-anchor="middle" dominant-baseline="central">${b2}</text></g>`;
    for (let t = 0; t < 4; t++) {
      const c = p + RNA4[t], b0 = a0 + t * 5.625, [tx, ty] = wPt((WR.r2 + WR.r3) / 2, b0 + 2.8125);
      s += `<g data-c="${c}"${dim(!on || on.has(c))}><title>${c} → ${aaLabel(aaOf(c))}</title><path d="${wArc(WR.r2, WR.r3, b0, b0 + 5.625)}" fill="${col[RNA4[t]]}${hexA(P ? .08 : .08)}" stroke="${line}" stroke-width="1.2"/>`
        + `<text x="${tx}" y="${ty}" fill="${col[RNA4[t]]}" font-size="15" font-weight="700" text-anchor="middle" dominant-baseline="central">${RNA4[t]}</text></g>`;
      if (on && on.has(c) && on.size <= 6) marks += `<path d="${wArc(WR.r2, WR.r3, b0, b0 + 5.625)}" fill="none" stroke="${P ? '#14181f' : '#ffb547'}" stroke-width="3"/>`;
    }
    let t = 0;
    while (t < 4) {
      const a = aaOf(p + RNA4[t]); let u = t;
      while (u < 3 && aaOf(p + RNA4[u + 1]) === a) u++;
      const g0 = a0 + t * 5.625, g1 = a0 + (u + 1) * 5.625, m = (g0 + g1) / 2, ch = CHEM_INFO[CHEM[a]];
      const h = hit(c => c.startsWith(p) && aaOf(c) === a);
      const fill = o.labels === 'blank' ? (P ? '#ffffff' : '#0e1726') : P ? ch.paper : ch.dark + hexA(.38);
      rim += `<g data-a="${a}"${dim(h)}><title>${aaLabel(a)}</title><path d="${wArc(WR.r3, WR.r4, g0, g1)}" fill="${fill}" stroke="${o.labels === 'blank' ? (P ? '#9aa3b2' : '#2c3b57') : line}" stroke-width="1.4"/>`;
      if (o.labels !== 'blank') {
        const txt = o.labels === 'name' ? aaLabel(a) + (a === 'M' ? ' (start)' : '') : a === '*' ? 'Stop' : `${AA3[a]} · ${a}${a === 'M' ? ' · start' : ''}`;
        const right = m < 180, rot = right ? m - 90 : m + 90;
        rim += `<text transform="translate(${ctr(WR.r3 + 12, m)}) rotate(${rot.toFixed(2)})" fill="${ink}" font-size="${o.labels === 'name' ? 13 : 15}" font-weight="${o.labels === 'name' ? 500 : 600}" text-anchor="${right ? 'start' : 'end'}" dominant-baseline="central">${txt}</text>`;
      }
      rim += '</g>';
      t = u + 1;
    }
  }
  return s + rim + marks + '</svg>';
}

// --- table, patterns and amino acid views (HTML) ---
function tableHTML() {
  const on = selCodons();
  let h = `<p class="cbcap"><b>The codon table.</b> Row = 1st letter · column = 2nd letter · line = 3rd letter</p><div class="ctable${on ? ' has-sel' : ''}"><div class="ch"><small>1st</small></div>`;
  h += [...RNA4].map(b => `<div class="ch"><span class="cc">${colored(b)}</span></div>`).join('') + '<div class="ch"><small>3rd</small></div>';
  for (const a of RNA4) {
    h += `<div class="rh">${colored(a)}</div>`;
    for (const b of RNA4) {
      h += '<div class="cbox">' + [...RNA4].map(t => {
        const c = a + b + t, x = aaOf(c);
        return `<button type="button" class="crow kfill k-${CHEM[x]}${on && on.has(c) ? ' on' : ''}" data-c="${c}">${colored(c)}<span class="ca">${aaShort(x)}${x !== '*' ? ` <small>${x}</small>` : ''}</span></button>`;
      }).join('') + '</div>';
    }
    h += `<div class="th3">${[...RNA4].map(t => `<span>${colored(t)}</span>`).join('')}</div>`;
  }
  return h + '</div>';
}
const MIDDLE_NOTE = { U: 'oily', C: 'small', A: 'water-loving or charged', G: 'mixed' };
function patternsHTML() {
  const on = selCodons(), pat = CODE_ST.pat;
  const typo = pat === 'typo' && CODE_ST.sel && CODE_ST.sel.t === 'c' ? new Set(typoSet(CODE_ST.sel.v).map(x => x.c)) : null;
  let h = `<p class="cbcap"><b>Grouped by the first two letters.</b> Each box is one 1st + 2nd letter pair.</p><div class="pgrid${on && !pat ? ' has-sel' : ''}"><div></div>`;
  h += [...RNA4].map(b => `<div class="ch">${colored(b)}<small class="${pat === 'middle' ? 'em' : ''}">middle ${b}: ${MIDDLE_NOTE[b]}</small></div>`).join('');
  for (const a of RNA4) {
    h += `<div class="rh">${colored(a)}</div>`;
    for (const b of RNA4) {
      const p = a + b, rules = [];
      let t = 0;
      while (t < 4) { const x = aaOf(p + RNA4[t]); let u = t; while (u < 3 && aaOf(p + RNA4[u + 1]) === x) u++; rules.push({ x, th: RNA4.slice(t, u + 1) }); t = u + 1; }
      let cls = '';
      if (pat === 'four') cls = rules.length === 1 ? ' hl' : ' fade';
      if (pat === 'middle') cls = '';
      if (typo) cls = CODONS.some(c => c.startsWith(p) && typo.has(c)) ? ' hl' : ' fade';
      if (!pat && on && [...on].some(c => c.startsWith(p))) cls = ' on';
      h += `<div class="pbox${cls}"><button type="button" class="pkey" data-p="${p}">${colored(p)}<span>${rules.length === 1 ? 'any 3rd letter' : ''}</span></button>`;
      h += rules.map(r => `<button type="button" class="prule kfill k-${CHEM[r.x]}" data-a="${r.x}"><i>+ ${r.th.length === 4 ? 'any' : r.th.split('').join('/')}</i><b>${aaShort(r.x)}</b></button>`).join('');
      h += '</div>';
    }
  }
  return h + '</div>';
}
function aminoHTML() {
  const on = CODE_ST.sel && CODE_ST.sel.t === 'a' ? CODE_ST.sel.v : null;
  const list = [...new Set(CODONS.map(aaOf))].map(a => ({ a, n: codonsFor(a).length }));
  let h = `<p class="cbcap"><b>Start from the amino acid.</b> 61 codons spell 20 amino acids, and 3 mean stop.</p><div class="group${on ? ' has-sel' : ''}">`;
  for (const n of [6, 4, 3, 2, 1]) {
    const rows = list.filter(r => r.n === n);
    h += `<div class="agrp"><h4>${n} codon${n > 1 ? 's' : ''} each</h4>` + rows.map(({ a }) =>
      `<button type="button" class="arow k-${CHEM[a]}${on === a ? ' on' : ''}" data-a="${a}"><span class="an"><span class="ksw"></span>${aaLabel(a)}${a !== '*' ? ` <small>${AA3[a]} · ${a}</small>` : ''}</span>`
      + `<span class="dots">${'<i></i>'.repeat(n)}</span><span class="rules">${shortHTML(a)}</span></button>`).join('') + '</div>';
  }
  return h + '</div>';
}

// --- board, readout, strip ---
function renderBoard() {
  if (!CODE_ST.open) return;
  const el = $('cbBody'), v = CODE_ST.view;
  el.className = v === 'wheel' ? '' : 'doc';
  if (v === 'wheel') el.innerHTML = `<p class="cbcap"><b>The codon wheel.</b> mRNA letters, read from the center out</p><div class="wfig">${wheelSVG({ paper: CODE_ST.paper, labels: CODE_ST.labels, sel: CODE_ST.sel })}</div>`;
  else el.innerHTML = v === 'table' ? tableHTML() : v === 'patterns' ? patternsHTML() : aminoHTML();
}
function readoutHTML() {
  const S = CODE_ST.sel;
  if (!S) return '<p class="hint">Tap any part of the board, type a codon above, or tap a codon in the strip.</p>';
  const kp = a => `<span class="kpill k-${CHEM[a]}"><span class="ksw"></span>${CHEM_INFO[CHEM[a]].long}</span>`;
  const chips = list => `<div class="cchips">${list.map(c => `<button type="button" data-c="${c}">${colored(c)}</button>`).join('')}</div>`;
  if (S.t === 'c') {
    const c = S.v, a = aaOf(c), syn = codonsFor(a).filter(x => x !== c), ty = typoSet(c);
    const n = { same: 0, similar: 0, diff: 0, stop: 0 };
    let grid = '<div class="typo">';
    for (let i = 0; i < 3; i++) {
      grid += `<span class="tl">${['1st', '2nd', '3rd'][i]}</span>`;
      ty.filter(x => x.i === i).forEach(x => {
        const e = effect(c, x.c), xa = aaOf(x.c), note = VARIANT_NOTE[c + '>' + x.c]; n[e]++;
        grid += `<button type="button" class="tcell e-${e}" data-c="${x.c}">${colored(x.c, i)}<small>${aaShort(xa)}</small>${note ? `<em>${note}</em>` : ''}</button>`;
      });
    }
    grid += '</div>';
    const sum = Object.entries(n).filter(([, v]) => v).map(([k, v]) => `${v} ${EFFECT[k].toLowerCase()}`).join(', ');
    return `<div class="box"><div class="cbig">${colored(c)}<span>→ <b>${aaLabel(a)}</b></span>${a !== '*' ? `<small>${AA3[a]} · ${a}</small>` : ''}</div>
      <div class="row">${kp(a)}${a === 'M' ? '<span class="kpill k-polar">Start codon</span>' : ''}</div>
      <p>In DNA (the coding strand) this is <span class="mono">${toDNA(c)}</span>.</p>
      <p>${syn.length ? (a === '*' ? 'The other stop codons:' : 'Other codons for the same amino acid:') : `No other codon makes ${aaLabel(a).toLowerCase()}.`}</p>${syn.length ? chips(syn) : ''}
      <h4>All nine one-letter typos</h4>${grid}
      <div class="elegend"><span class="e-same">Silent</span><span class="e-similar">Similar</span><span class="e-diff">Different</span><span class="e-stop">Stop</span></div>
      <p class="hint">Of these 9: ${sum}.${c === 'GAG' ? ' GAG → GUG is the sickle cell change (HbS), and GAG → AAG is hemoglobin C.' : ''}${a === '*' ? ' A change that turns a stop into an amino acid makes the protein run on too long.' : ''}</p></div>`;
  }
  if (S.t === 'p') {
    const list = CODONS.filter(c => c.startsWith(S.v)), aas = [...new Set(list.map(aaOf))];
    const body = S.v.length === 2
      ? `<p>${aas.length === 1 ? `The third letter doesn’t matter: all four are <b>${aaLabel(aas[0]).toLowerCase()}</b>.` : `The third letter decides between ${aas.map(a => '<b>' + aaShort(a) + '</b>').join(' and ')}.`}</p>`
      : `<p>16 codons, ${aas.filter(a => a !== '*').length} amino acids: ${aas.map(aaShort).join(', ')}.</p>`;
    return `<div class="box"><div class="cbig">${colored(S.v)}<span>+ ${3 - S.v.length === 1 ? 'one more letter' : 'two more letters'}</span></div>${body}${chips(list)}</div>`;
  }
  const a = S.v, list = codonsFor(a);
  return `<div class="box"><div class="cbig"><b>${aaLabel(a)}</b>${a !== '*' ? `<small>${AA3[a]} · ${a}</small>` : ''}</div><div class="row">${kp(a)}</div>
    <p>${list.length} codon${list.length > 1 ? 's' : ''}: <span class="mono">${shorthand(a).map(([p, t]) => `${p} + ${t}`).join(' · ')}</span></p>${chips(list)}
    ${a === 'M' ? '<p>AUG also marks where reading starts, so almost every protein begins with methionine.</p>' : a === '*' ? '<p>Stop codons have no amino acid. They tell the ribosome to let go of the finished protein.</p>' : ''}</div>`;
}
function renderCodeStrip() {
  const rna = DEC_SRC[CODE_ST.src].seq.replace(/T/g, 'U'), on = selCodons(), sel = CODE_ST.sel;
  let start = rna.indexOf('AUG'); if (start < 0) start = 0;
  let h = `<div class="cstrip"><span class="lbl">mRNA 5′</span>`;
  if (start) h += `<span class="clead" title="Before the start codon: not read">${rna.slice(0, start)}</span>`;
  let i = start, k = 0;
  for (; i + 2 < rna.length; i += 3, k++) {
    const c = rna.slice(i, i + 3), a = aaOf(c), hl = on && (sel.t !== 'p' || c.startsWith(sel.v)) && on.has(c);
    h += `<button type="button" class="cdn${hl ? ' on' : ''}" data-c="${c}" aria-label="Codon ${k + 1}: ${c}, ${aaLabel(a)}">${colored(c)}<small>${aaShort(a)}</small></button>`;
    if (a === '*') { i += 3; break; }
  }
  if (i < rna.length) h += `<span class="clead" title="Not read as codons">${rna.slice(i)}</span>`;
  stripEl.innerHTML = h + `<span class="lbl r" style="padding-left:6px">3′</span></div>`;
  const first = stripEl.querySelector('.cdn.on');   // scroll the strip only (scrollIntoView would also scroll the page)
  if (first && (first.offsetLeft < stripEl.scrollLeft || first.offsetLeft + first.offsetWidth > stripEl.scrollLeft + stripEl.clientWidth)) stripEl.scrollLeft = first.offsetLeft - 80;
}
function codeSelect(sel) {
  CODE_ST.sel = sel;
  if (sel && sel.t === 'c') $('codonIn').value = sel.v;
  $('codeOut').innerHTML = readoutHTML();
  renderBoard();
  if (CODE_ST.open) renderCodeStrip();
}
function codeHash() {
  try { history.replaceState(null, '', '#codons' + (CODE_ST.view === 'wheel' ? '' : '-' + CODE_ST.view)); } catch (e) { /* hash optional */ }
}
function setCodeView(v) {
  CODE_ST.view = v; setSeg('codeSeg', v);
  $('codeHow').textContent = CODE_HOW[v];
  $('wheelOpts').hidden = v !== 'wheel';
  $('patOpts').hidden = v !== 'patterns';
  if (CODE_ST.open) { $('structLabel').textContent = `The genetic code · ${({ wheel: 'codon wheel', table: 'codon table', patterns: 'patterns', amino: 'by amino acid' })[v]}`; codeHash(); }
  renderBoard();
}
function setCodeOpen(open) {
  if (open === CODE_ST.open) return;
  CODE_ST.open = open;
  $('codeBoard').hidden = !open;
  view.classList.toggle('codeOn', open);
  if (open) {
    CODE_ST.prevLabel = $('structLabel').textContent;
    const P = state.proc; if (P && P.playing) { P.playing = false; updatePlayBtn(); }
    setCodeView(CODE_ST.view);
    renderCodeStrip();
  } else {
    $('structLabel').textContent = CODE_ST.prevLabel;
    renderStrip(); if (state.proc) applyProc();
    if (/^#codons/.test(location.hash)) { try { history.replaceState(null, '', location.pathname + location.search); } catch (e) { /* ignore */ } }
    touch();
  }
}
function setPattern(p) {
  CODE_ST.pat = CODE_ST.pat === p ? null : p;
  document.querySelectorAll('[data-pat]').forEach(b => b.setAttribute('aria-pressed', String(b.dataset.pat === CODE_ST.pat)));
  if (CODE_ST.pat === 'typo' && !(CODE_ST.sel && CODE_ST.sel.t === 'c')) { codeSelect({ t: 'c', v: 'GAG' }); return; }
  renderBoard();
}
function openCode(act) {
  if (act.src) { CODE_ST.src = act.src; setSeg('decSeg', act.src); }
  showTab('code'); setCodeView(act.code);
  if (act.codon) codeSelect({ t: 'c', v: act.codon });
  if (act.pat && CODE_ST.pat !== act.pat) setPattern(act.pat);
}
function pickFrom(e) {
  const t = e.target.closest('[data-c],[data-p],[data-a]'); if (!t) return;
  const d = t.dataset, sel = d.c ? { t: 'c', v: d.c } : d.p ? { t: 'p', v: d.p } : { t: 'a', v: d.a };
  const S = CODE_ST.sel;
  codeSelect(S && S.t === sel.t && S.v === sel.v && !d.c ? null : sel);
}
$('cbBody').addEventListener('click', pickFrom);
$('codeOut').addEventListener('click', pickFrom);
stripEl.addEventListener('click', e => { if (CODE_ST.open) pickFrom(e); });
segInit('codeSeg', 'codeView', v => setCodeView(v));
segInit('wlabSeg', 'wheelLabels', v => { CODE_ST.labels = v; renderBoard(); });
segInit('decSeg', 'decode', v => { CODE_ST.src = v; renderCodeStrip(); });
$('tgPaper').addEventListener('change', e => { CODE_ST.paper = e.target.checked; renderBoard(); });
$('patOpts').addEventListener('click', e => { const b = e.target.closest('[data-pat]'); if (b) setPattern(b.dataset.pat); });
$('codonIn').addEventListener('input', e => {
  const v = e.target.value.toUpperCase().replace(/T/g, 'U').replace(/[^ACGU]/g, '').slice(0, 3);
  e.target.value = v;
  if (v.length === 3) codeSelect({ t: 'c', v });
});
$('codonRand').addEventListener('click', () => codeSelect({ t: 'c', v: CODONS[Math.floor(Math.random() * 64)] }));
$('codonClear').addEventListener('click', () => { $('codonIn').value = ''; codeSelect(null); });
$('copySvg').addEventListener('click', () => {
  const svg = wheelSVG({ paper: CODE_ST.paper, labels: CODE_ST.labels, sel: null, bg: true }), msg = $('copyMsg');
  const ok = () => { msg.textContent = `Copied the ${CODE_ST.labels === 'blank' ? 'blank-rim ' : ''}wheel${CODE_ST.paper ? ' in paper colors' : ''}. Paste it into Figma or Illustrator, or into a text file saved as .svg.`; };
  const no = () => { msg.textContent = 'This browser blocked copying. Turn on Paper colors and take a screenshot of the board instead.'; };
  try { navigator.clipboard.writeText(svg).then(ok, no); } catch (e) { no(); }
});
$('chemLegend').innerHTML = Object.entries(CHEM_INFO).map(([k, c]) => `<span class="k-${k}"><i style="background:${c.dark}"></i>${c.long}</span>`).join('');
setCodeView('wheel');
$('codeOut').innerHTML = readoutHTML();

