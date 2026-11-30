// ---------- process control ----------
function startProc(id, p0) {
  const def = PROCS[id];
  if (def.check && !def.check()) {
    showTab('look');
    if (state.source !== 'build') { state.source = 'build'; setSeg('srcSeg', 'build'); $('buildBox').hidden = false; }
    const msg = $('seqMsg'); msg.textContent = 'EcoRI needs the site GAATTC in strand 1. Add it, or pick the GENETICS gene preset.'; msg.className = 'hint err';
    rebuild(); return;
  }
  if (state.proc) teardownProc();
  state.view = null; clearPsel();
  if (state.molPV) { state.molPV.dispose(); state.molPV = null; }
  if (state.source !== 'build') { state.source = 'build'; setSeg('srcSeg', 'build'); $('buildBox').hidden = false; }
  state.sel = null; $('pickCard').hidden = true;
  clearTags();
  const P = { id, def, p: p0 || 0, playing: true, speed: +$('speed').value, proteins: [] };
  state.proc = P;
  if (def.scheme && def.scheme !== state.scheme) { state.scheme = def.scheme; setSeg('schemeSeg', def.scheme); }
  if (def.style && def.style !== state.style) { state.style = def.style; setSeg('styleSeg', def.style); $('schemeSeg').querySelector('[data-v="element"]').disabled = true; }
  updateLegend();
  def.setup(P);
  createMeshes(); renderMolInfo();
  renderStrip();
  document.querySelectorAll('.pcard').forEach(c => c.setAttribute('aria-pressed', String(c.dataset.proc === id)));
  $('procBar').hidden = false; document.body.classList.add('procOn');
  $('structLabel').textContent = def.label ? def.label(P) : `${def.title} · ${M.N} base pairs`;
  applyProc();
  frameView(true); autoFrame = true;
  updatePlayBtn();
  try { history.replaceState(null, '', '#' + id); } catch (e) { /* hash optional */ }
}
function applyProc() {
  const P = state.proc; if (!P) return;
  P.def.apply(P, P.p);
  $('scrub').value = Math.round(P.p * 1000);
  let i = 0; P.steps.forEach((s, j) => { if (P.p >= s[0]) i = j; });
  if (i !== P.stepShown) { P.stepShown = i; $('narrStep').textContent = `${P.def.title} · step ${i + 1} of ${P.steps.length}`; $('narrText').textContent = P.steps[i][1]; }
  touch();
}
function teardownProc() {
  const P = state.proc; if (!P) return;
  P.proteins.forEach(pg => pg.dispose ? pg.dispose() : root.remove(pg.group));
  if (P.def.teardown) P.def.teardown(P);
  clearTags();
  state.proc = null;
}
function endProcUI() {
  teardownProc(); autoFrame = false;
  $('procBar').hidden = true; document.body.classList.remove('procOn');
  document.querySelectorAll('.pcard').forEach(c => c.setAttribute('aria-pressed', 'false'));
}
function exitProc() {
  endProcUI(); state.card = null; markCards();
  try { history.replaceState(null, '', location.pathname + location.search); } catch (e) { /* ignore */ }
  rebuild();
}
function updatePlayBtn() { const P = state.proc; $('playBtn').textContent = P && P.playing ? 'Pause' : (P && P.p >= 1 ? 'Replay' : 'Play'); }
$('playBtn').addEventListener('click', () => {
  const P = state.proc; if (!P) return;
  if (P.p >= 1) P.p = 0;
  P.playing = !P.playing; updatePlayBtn(); dirty = true;
});
$('restartBtn').addEventListener('click', () => { const P = state.proc; if (!P) return; P.p = 0; P.playing = true; P.shown = -1; autoFrame = true; applyProc(); updatePlayBtn(); });
$('scrub').addEventListener('input', e => { const P = state.proc; if (!P) return; P.p = e.target.value / 1000; P.playing = false; updatePlayBtn(); applyProc(); });
$('speed').addEventListener('change', e => { if (state.proc) state.proc.speed = +e.target.value; });
$('exitBtn').addEventListener('click', exitProc);
document.querySelectorAll('.pcard').forEach(c => c.addEventListener('click', () => startProc(c.dataset.proc)));

