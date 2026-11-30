// ---------- boot ----------
validateSeq();
updateLegend();
if (!QUAL[state.quality].spin) state.spin = false;
applyPixelRatio();
setSeg('qualSeg', state.quality);
$('qualNote').textContent = `Picked automatically from this device\u2019s measured frame time. Pixel ratio ${QUAL[state.quality].px}\u00d7.`;
$('tgSpin').checked = state.spin;
rebuild();
resize();
setLesson(1);
const h0 = (location.hash || '').slice(1);
const lm = /^lesson-([1-5])$/.exec(h0);
if (lm) { setLesson(+lm[1]); runCard(+lm[1], 0); }
else if (/^codons(-(table|patterns|amino))?$/.test(h0)) { showTab('code'); setCodeView(h0.split('-')[1] || 'wheel'); }
else if (Object.prototype.hasOwnProperty.call(PROCS, h0)) { state.source = 'build'; setSeg('srcSeg', 'build'); $('buildBox').hidden = false; showTab('proc'); startProc(h0); }
requestAnimationFrame(loop);
window.__dna = { state, code: CODE_ST, codeSelect, setCodeView, wheelSVG, showTab, get model() { return M; }, startProc, exitProc, select, runCard, setLesson, mutateAt, setQuality, QUAL, setP: p => { if (state.proc) { state.proc.p = p; state.proc.playing = false; applyProc(); } } };
