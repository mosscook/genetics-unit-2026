// ---------- meshes ----------
function disposeMeshes() {
  Object.values(meshes).forEach(o => { root.remove(o.mesh); o.mesh.dispose && o.mesh.dispose(); });
  for (const k in meshes) delete meshes[k];
  [linkMesh, hbMesh, axisMesh].forEach(m => { if (m) { root.remove(m); m.geometry !== CYL && m.geometry !== CYL_CAP && m.geometry.dispose(); } });
  linkMesh = hbMesh = axisMesh = null;
}
function createMeshes() {
  disposeMeshes();
  const groups = {};
  M.nucs.forEach(n => { (groups[n.key] = groups[n.key] || []).push(n); });
  for (const key in groups) {
    const mesh = new THREE.InstancedMesh(nucGeometry(key, state.style, state.scheme), material, groups[key].length);
    mesh.frustumCulled = false;
    groups[key].forEach((n, i) => { n.slot = i; mesh.setColorAt(i, new THREE.Color(1, 1, 1)); });
    meshes[key] = { mesh, nucs: groups[key] };
    root.add(mesh);
  }
  linkMesh = new THREE.InstancedMesh(CYL_CAP, linkMat, Math.max(1, M.links.length));
  linkMesh.frustumCulled = false;
  for (let i = 0; i < M.links.length; i++) linkMesh.setColorAt(i, new THREE.Color(1, 1, 1));
  linkMesh.setColorAt(0, new THREE.Color(1, 1, 1)); linkMesh.count = M.links.length;
  root.add(linkMesh);
  const nhb = M.pairs.reduce((s, p) => s + p.hb.length, 0) * 3;
  hbMesh = new THREE.InstancedMesh(CYL, hbMat, Math.max(1, nhb));
  hbMesh.frustumCulled = false;
  hbMesh.count = nhb;
  root.add(hbMesh);
  const span = (M.N - 1) * RISE / 2 + 8;
  axisMesh = new THREE.Mesh(new THREE.CylinderGeometry(.35, .35, span * 2, 8), new THREE.MeshBasicMaterial({ color: 0xffb547 }));
  axisMesh.rotation.z = Math.PI / 2;
  root.add(axisMesh);
  colorsDirty = true; touch();
}
function restyle() {
  for (const key in meshes) meshes[key].mesh.geometry = nucGeometry(key, state.style, state.scheme);
  PVIEWS.forEach(pv => pv.refresh());
  colorsDirty = true; touch();
}

function GEO_RESET() { for (const k in GEO) { GEO[k].dispose(); delete GEO[k]; } }
function setQuality(q, auto) {
  if (!QUAL[q]) return;
  const was = state.quality;
  state.quality = q;
  if (!auto) { state.autoQuality = false; perf.settled = true; }
  applyPixelRatio();
  if (QUAL[q].lo.join() !== QUAL[was].lo.join() || QUAL[q].hi.join() !== QUAL[was].hi.join() || was !== q) {
    buildBaseGeometry(); GEO_RESET();
    if (M) createMeshes();
    if (state.proc && state.proc.C && state.proc.id === 'crispr') { state.proc.C = cas9Obj(); state.proc.proteins[0].group = state.proc.C.grp; applyProc(); }
    if (state.proc && state.proc.def.onQuality) state.proc.def.onQuality(state.proc);
  }
  if (!QUAL[q].spin && state.spin) { state.spin = false; const t = $('tgSpin'); if (t) t.checked = false; }
  const seg = $('qualSeg'); if (seg) setSeg('qualSeg', q);
  const note = $('qualNote');
  if (note) note.textContent = state.autoQuality
    ? `Picked automatically from this device\u2019s measured frame time. Pixel ratio ${QUAL[q].px}\u00d7.`
    : `Set by hand. Pixel ratio ${QUAL[q].px}\u00d7.`;
  touch();
}

let colorsDirty = true;
const _c = new THREE.Color(), _c2 = new THREE.Color();
function nucTint(n, out) {
  if (state.scheme === 'strand') out.setHex(n.primer ? COL.strand.primer : COL.strand[n.strand]);
  else if (n.primer) out.setHex(0xffc2e2);
  else out.setRGB(1, 1, 1);
  if (state.sel && state.sel !== n) out.multiplyScalar(.28);
  else if (!state.sel && M.focusOn && !n.focus) out.multiplyScalar(.36);
  return out;
}
function linkColor(l, out) {
  const n = l.b;
  if (state.scheme === 'strand') out.setHex(n.primer ? COL.strand.primer : COL.strand[n.strand]);
  else if (state.scheme === 'element' || state.scheme === 'part') out.setHex(COL.part.phosphate);
  else out.setHex(COL.neutral);
  if (state.sel && state.sel !== l.a && state.sel !== l.b) out.multiplyScalar(.28);
  else if (!state.sel && M.focusOn && !l.a.focus && !l.b.focus) out.multiplyScalar(.36);
  return out;
}
const _pa = new THREE.Vector3(), _pb = new THREE.Vector3(), _mid = new THREE.Vector3();
function atomWorld(n, name, out) {
  const def = DEFS[n.key]; const i = def.idx[name];
  if (i === undefined) return null;
  return out.copy(def.atoms[i].p).applyMatrix4(n.matrix);
}
function syncInstances() {
  for (const key in meshes) {
    const { mesh, nucs } = meshes[key];
    for (let i = 0; i < nucs.length; i++) {
      const n = nucs[i];
      mesh.setMatrixAt(i, n.on ? n.matrix : ZERO);
      if (colorsDirty) mesh.setColorAt(i, nucTint(n, _c));
    }
    mesh.instanceMatrix.needsUpdate = true;
    if (colorsDirty && mesh.instanceColor) mesh.instanceColor.needsUpdate = true;
  }
  // backbone links
  const lr = state.style === 'cartoon' ? .75 : .16;
  const showLinks = state.style !== 'space';
  M.links.forEach((l, i) => {
    let ok = showLinks && l.a.on && l.b.on && !l.cut;
    if (ok) {
      const a = atomWorld(l.a, "O3'", _pa), b = atomWorld(l.b, 'P', _pb) || atomWorld(l.b, "O5'", _pb);
      const len = a && b ? a.distanceTo(b) : 99;
      if (len > 9 || len < .01) ok = false;
      else { _q.setFromUnitVectors(UP, _v1.subVectors(b, a).multiplyScalar(1 / len)); _m.compose(_mid.addVectors(a, b).multiplyScalar(.5), _q, _s.set(lr, len, lr)); linkMesh.setMatrixAt(i, _m); }
    }
    if (!ok) linkMesh.setMatrixAt(i, ZERO);
    if (colorsDirty) linkMesh.setColorAt(i, linkColor(l, _c));
  });
  linkMesh.instanceMatrix.needsUpdate = true;
  if (colorsDirty && linkMesh.instanceColor) linkMesh.instanceColor.needsUpdate = true;
  // hydrogen bonds as dashes
  let h = 0;
  const showHb = state.hb && state.style !== 'space';
  M.pairs.forEach(pr => {
    pr.hb.forEach(([x, y]) => {
      const vis = showHb && pr.on && pr.a.on && pr.b.on && (!state.sel || state.sel === pr.a || state.sel === pr.b);
      let ok = false;
      if (vis) {
        const a = atomWorld(pr.a, x, _pa), b = atomWorld(pr.b, y, _pb);
        if (a && b) {
          const len = a.distanceTo(b);
          if (len < 4.2) {
            ok = true;
            _q.setFromUnitVectors(UP, _v1.subVectors(b, a).multiplyScalar(1 / len));
            for (let d = 0; d < 3; d++) {
              const t0 = .12 + d * .29, t1 = t0 + .17;
              _v2.copy(a).addScaledVector(_v1, len * (t0 + t1) / 2);
              _m.compose(_v2, _q, _s.set(.11, len * (t1 - t0), .11));
              hbMesh.setMatrixAt(h + d, _m);
            }
          }
        }
      }
      if (!ok) for (let d = 0; d < 3; d++) hbMesh.setMatrixAt(h + d, ZERO);
      h += 3;
    });
  });
  hbMesh.instanceMatrix.needsUpdate = true;
  axisMesh.visible = state.axis && !state.proc && M.kind !== 'alleles' && M.kind !== 'mol';
  colorsDirty = false;
}

