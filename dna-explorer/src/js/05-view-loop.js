// ---------- labels ----------
const labelsEl = document.getElementById('labels');
let tags = [];
function clearTags() { labelsEl.innerHTML = ''; tags = []; }
function addTag(text, cls, anchorFn, color) {
  const el = document.createElement('div'); el.className = 'tag ' + (cls || ''); el.textContent = text;
  if (color) el.style.color = color;
  labelsEl.appendChild(el);
  const t = { el, anchor: anchorFn, visible: true }; tags.push(t); return t;
}
const hex = n => '#' + n.toString(16).padStart(6, '0');
function lookTags() {
  clearTags();
  if (M.kind === 'alleles') { alleleTags(); return; }
  if (M.kind === 'mol') {
    const pv = state.molPV;
    if (pv && pv.P && pv.opts.hl) pv.opts.hl.forEach(ri => {
      const r = pv.P.res[ri], a = findAtom(pv.P, ri, 'CA'); if (a < 0) return;
      const label = (state.molId === '4HHB' ? 'β' : pv.P.chains[r.ci].id) + r.resi + ' ' + (AA3[AA3TO1[r.resn]] || r.resn);
      addTag(label, 'note', out => apos(pv.P, a, out).add(V3(0, 6, 0)));
    });
    return;
  }
  if (!state.labels || state.proc) return;
  const N = M.N;
  const end = (n, atom, dx, txt, color) => addTag(txt, 'end', out => { const p = atomWorld(n, atom, out) || atomWorld(n, "O5'", out); if (!p) return null; p.x += dx; return p; }, color);
  end(M.S1[0], 'P', -4, '5′', hex(COL.strand.S1));
  end(M.S1[N - 1], "O3'", 4, '3′', hex(COL.strand.S1));
  end(M.S2[N - 1], 'P', 4, '5′', hex(COL.strand.S2));
  end(M.S2[0], "O3'", -4, '3′', hex(COL.strand.S2));
  // grooves: +x of a base-pair frame faces the major groove, -x the minor groove
  const frameOf = k => {
    if (M.kind === 'crystal') { const f = D.crystalFrames[k]; return { o: new THREE.Vector3(f[0] + gapX(k), f[1], f[2]), x: new THREE.Vector3(f[3], f[4], f[5]) }; }
    straightFrame(_fr, k); return { o: new THREE.Vector3(xOf(k), 0, 0), x: new THREE.Vector3(1, 0, 0).transformDirection(_fr) };
  };
  const km = Math.floor(N / 2);
  const g1 = frameOf(km), g2 = frameOf(Math.min(N - 1, km + 2));
  addTag('major groove', 'groove', out => out.copy(g1.o).addScaledVector(g1.x, 13));
  addTag('minor groove', 'groove', out => out.copy(g2.o).addScaledVector(g2.x, -12));
}
function alleleTags() {
  const codons = [...new Set(M.diffs.map(k => Math.floor(k / 3)))];
  M.dups.forEach((d, di) => {
    addTag(ALLELES[d.key].name, 'end', out => out.set(xOf(0) - 18, d.y, 0), di ? '#ffd9a0' : '#bfe3ff');
    codons.forEach((ci, j) => {
      const c = d.seq.slice(ci * 3, ci * 3 + 3), aa = aaOf(c), off = 15 + (j % 2) * 9;
      addTag(`${c} · ${aa === '*' ? 'STOP' : AA3[aa]}`, 'note', out => out.set(xOf(ci * 3 + 1), d.y + (di ? -off : off), 0));
    });
  });
}
const _proj = new THREE.Vector3();
function placeTags() {
  const w = view.clientWidth, h = view.clientHeight;
  root.updateMatrixWorld();
  tags.forEach(t => {
    const p = t.visible ? t.anchor(_proj) : null;
    if (!p) { t.el.style.display = 'none'; return; }
    p.applyMatrix4(root.matrixWorld).project(camera);
    if (p.z > 1 || p.z < -1) { t.el.style.display = 'none'; return; }
    t.el.style.display = '';
    t.el.style.transform = `translate(${((p.x + 1) / 2 * w).toFixed(1)}px, ${((1 - p.y) / 2 * h).toFixed(1)}px) translate(-50%, -50%)`;
  });
}

// ---------- camera ----------
let autoFrame = false;
const camGoal = { c: new THREE.Vector3(), r: 60 };
function modelSphere(out) {
  if (state.proc && state.proc.focus) return { c: state.proc.focus.c.clone(), r: state.proc.focus.r };
  if (M.kind === 'mol') { const P = state.molPV && state.molPV.P; return P ? { c: P.center.clone(), r: P.radius + 4 } : { c: new THREE.Vector3(), r: 60 }; }
  const box = new THREE.Box3(); let any = false;
  M.nucs.forEach(n => { if (n.on) { _v1.copy(DEFS[n.key].center).applyMatrix4(n.matrix); box.expandByPoint(_v1); any = true; } });
  if (state.proc) state.proc.proteins.forEach(pg => {
    if (!pg.group.visible || pg.frame === false) return;
    if (pg.radius) { box.expandByPoint(_v1.copy(pg.group.position).addScalar(pg.radius)); box.expandByPoint(_v1.copy(pg.group.position).addScalar(-pg.radius)); }
    else box.expandByPoint(_v1.copy(pg.group.position));
  });
  if (!any) return { c: new THREE.Vector3(), r: 60 };
  const c = box.getCenter(new THREE.Vector3()); const r = box.getSize(_v2).length() / 2 + 14;
  return { c, r };
}
function fitDist(r) {
  const vf = camera.fov * Math.PI / 180; const hf = 2 * Math.atan(Math.tan(vf / 2) * camera.aspect);
  return r / Math.sin(Math.min(vf, hf) / 2);
}
function frameView(instant) {
  root.rotation.set(0, 0, 0);
  const s = modelSphere();
  camGoal.c.copy(s.c); camGoal.r = s.r;
  if (instant) {
    controls.target.copy(s.c);
    camera.position.set(s.c.x, s.c.y + s.r * .12, s.c.z + fitDist(s.r));
    camera.lookAt(s.c); controls.update();
  }
  dirty = true;
}
function stepAutoFrame() {
  if (!autoFrame) return;
  const s = modelSphere();
  if (state.proc && state.proc.camDirect) {
    // zoom ladder: the process drives the camera directly, and the depth range follows the zoom
    camGoal.c.copy(s.c); camGoal.r = s.r;
    const d = fitDist(s.r); camera.near = d * .06; camera.far = d * 40; camera.updateProjectionMatrix();
  } else { camGoal.c.lerp(s.c, .06); camGoal.r = lerp(camGoal.r, s.r, .05); }
  const dir = _v3.subVectors(camera.position, controls.target).normalize();
  controls.target.copy(camGoal.c);
  camera.position.copy(camGoal.c).addScaledVector(dir, fitDist(camGoal.r));
  camera.lookAt(controls.target);
}

// ---------- resize & render loop ----------
function resize() {
  const w = view.clientWidth, h = view.clientHeight;
  if (!w || !h) return;
  renderer.setSize(w, h, false); camera.aspect = w / h; camera.updateProjectionMatrix(); dirty = true;
}
new ResizeObserver(resize).observe(view);
// Measure real frame cost rather than trusting the user agent: a 2019 Celeron and a
// 2025 Chromebook Plus look identical from JavaScript.
const perf = { s: [], retests: 0, settled: false };
function notePerf(ms) {
  if (perf.settled || !state.autoQuality) return;
  perf.s.push(ms);
  if (perf.s.length < 45) return;
  const med = perf.s.slice().sort((a, b) => a - b)[Math.floor(perf.s.length / 2)];
  perf.s.length = 0;
  const i = QORDER.indexOf(state.quality);
  if (med > 30 && i < QORDER.length - 1 && perf.retests < 2) { perf.retests++; setQuality(QORDER[i + 1], true); }
  else perf.settled = true;
}
let ctxLost = false;
canvas.addEventListener('webglcontextlost', e => { e.preventDefault(); ctxLost = true; });
canvas.addEventListener('webglcontextrestored', () => { ctxLost = false; GEO_RESET(); createMeshes(); dirty = true; });
let last = performance.now();
function loop(now) {
  const dt = Math.min(.05, (now - last) / 1000); last = now;
  if (ctxLost || CODE_ST.open || HOME.open) { requestAnimationFrame(loop); return; }   // the codon board or home screen covers the 3D view: don't draw it
  let changed = dirty;
  if (state.spin && !state.proc) {
    if (M.kind === 'alleles') { M.phi += dt * .35; layoutAlleles(); touch(); }
    else root.rotation.x += dt * .35;
    changed = true;
  }
  if (state.proc && state.proc.playing) {
    const P = state.proc;
    P.p = clamp(P.p + dt * P.speed / P.def.duration * (P.def.rate ? P.def.rate(P.p) : 1));
    if (P.p >= 1) { P.playing = false; updatePlayBtn(); }
    applyProc(); changed = true;
  }
  if (autoFrame && state.proc) { stepAutoFrame(); changed = true; }
  if (needSync) { syncInstances(); needSync = false; changed = true; }
  if (changed) {
    const t0 = performance.now();
    if (state.proc && state.proc.def.frame) state.proc.def.frame(state.proc);
    placeTags(); renderer.render(scene, camera); dirty = false;
    notePerf(performance.now() - t0);
  }
  requestAnimationFrame(loop);
}

