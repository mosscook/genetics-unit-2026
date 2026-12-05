// ---------- home screen: "Genes & Heredity" over a slow flight through loose DNA ----------
// An aesthetic impression, not a model: long helices drift past in a dark, luminous nucleus, lit from behind by a
// warm glow far below. Built to cost almost nothing on a school Chromebook:
//  * one draw call for every strand: an instanced ribbon whose shape (bend, helix, twist, thermal jiggle) is all
//    worked out in the vertex shader, so the CPU only shifts and sorts ~150 numbers a frame;
//  * ribbons always face the camera and fake their roundness from the across-coordinate, so a "tube" is 2 vertices
//    wide; the rim/backlight/halo terms stand in for real lighting and bloom;
//  * the light source, glow and fog are one full-screen gradient, not post-processing;
//  * strands that pass the camera are recycled to the far end, so the flight never ends;
//  * the scene renders at a reduced pixel ratio (the soft glow hides it), steps down if frames run slow, stops when
//    the page is hidden, and holds still for prefers-reduced-motion.
// It has its own small WebGL context, created when the screen opens and released when it closes, and the main 3D
// view does not draw while it is up.
const HOME = { open: false };
const HOME_TIER = {
  full:     { n: 180, seg: 56,  px: 1.25, dust: 500 },
  standard: { n: 130, seg: 48,  px: 1,    dust: 300 },
  light:    { n: 80,  seg: 36,  px: .7,   dust: 0 },
};
const HOME_ORDER = ['full', 'standard', 'light'];
const HOME_DEPTH = 300, HOME_LEN = 70, HOME_SPEED = 3.2;   // world units ≈ nm: helix radius 1, pitch 3.4

const HOME_VS = /* glsl */`
attribute vec2 aP;           // u along the strand 0..1, side -1..1
attribute vec4 iA;           // centre xyz, helix phase
attribute vec4 iB;           // direction xyz, twist rate
attribute vec4 iC;           // bend angle, bend amount, jiggle rate, seed
uniform float uTime, uLen, uPx, uMinPx, uFar;
varying vec2 vUV;            // x: distance along the axis (units), y: distance across the ribbon (units)
varying float vAlpha, vDepth, vY, vTh, vPx;
varying vec3 vRay;
const float HALF = 2.1;      // half-width of the ribbon: helix radius 1 + backbone 0.3 + room for the glow
vec3 bn, bn2;
vec3 axisAt(float s) {
  float a = iC.y, w = iC.w, j = iC.z;
  vec3 p = iA.xyz + iB.xyz * s;
  p += bn * a * sin(s * .045 + w) + bn2 * a * .55 * sin(s * .08 + w * 1.7);          // a gentle, permanent bend
  p += (bn * sin(uTime * j + s * .11 + w * 3.1) + bn2 * cos(uTime * j * 1.3 + s * .07 + w * 5.3)) * .9; // thermal jiggle
  return p;
}
void main() {
  vec3 d = iB.xyz;
  vec3 n1 = normalize(cross(d, abs(d.y) < .9 ? vec3(0., 1., 0.) : vec3(1., 0., 0.)));
  vec3 n2 = cross(d, n1);
  bn = cos(iC.x) * n1 + sin(iC.x) * n2; bn2 = cross(d, bn);
  float s = (aP.x - .5) * uLen;
  vec3 p = axisAt(s), tan = axisAt(s + .5) - axisAt(s - .5);
  vec4 mv = modelViewMatrix * vec4(p, 1.);
  vec3 tv = normalize(mat3(modelViewMatrix) * tan);
  float z = max(-mv.z, .1);
  vec3 side = normalize(cross(tv, mv.xyz));
  // keep far strands at least uMinPx wide and fade them instead, so thin lines don't shimmer
  float w = HALF, px = w * uPx / z, fade = 1.;
  if (px < uMinPx) { fade = px / uMinPx; w = uMinPx * z / uPx; }
  mv.xyz += side * aP.y * w;
  float ends = smoothstep(0., .1, aP.x) * smoothstep(1., .9, aP.x);
  vAlpha = fade * ends * smoothstep(3., 14., z) * smoothstep(uFar, uFar * .55, z);
  vUV = vec2(s, aP.y * HALF); vDepth = z; vY = p.y; vRay = normalize(mv.xyz);
  vTh = iA.w + uTime * iB.w; vPx = px;
  gl_Position = projectionMatrix * mv;
}`;
// The double helix is painted, not modelled: across a flat camera-facing ribbon the fragment shader draws the two
// backbones as R·cos(θ) and R·cos(θ + groove), shades them as round tubes, puts the one turned away behind, and
// draws base pairs between them. Base pairs fade out by themselves once they get thinner than a pixel.
const HOME_FS = /* glsl */`
uniform vec3 uLight;         // direction to the light, view space
uniform float uFog;
varying vec2 vUV;
varying float vAlpha, vDepth, vY, vTh, vPx;
varying vec3 vRay;
const float PITCH = 3.4, R = 1., TUBE = .3, GROOVE = 2.3, K = 6.2832 / 3.4;
vec3 warm = vec3(1., .58, .24), cool = vec3(.09, .2, .38);
float scatter, low, f;
// one backbone: returns premultiplied colour + coverage for the tube at angle th
vec4 tube(float y, float th, float front) {
  float c = R * cos(th), slope = R * K * sin(th);
  float dd = abs(y - c) / sqrt(1. + slope * slope);        // perpendicular distance to the projected backbone
  float aa = fwidth(y) * 1.2;
  float cov = 1. - smoothstep(TUBE - aa, TUBE + aa, dd);
  float nz = sqrt(max(0., 1. - min(dd / TUBE, 1.) * min(dd / TUBE, 1.)));
  float rim = pow(1. - nz, 1.6);
  float shade = mix(.55, 1., front);                         // the far side of the helix is in shadow
  vec3 body = cool * (.35 + .5 * nz) * shade + warm * low * .08;
  vec3 emit = warm * rim * (.22 + scatter * 1.7 + low * .35) * shade + vec3(.35, .6, 1.) * rim * .06;
  float halo = exp(-dd * dd * 4.) * (1. - cov);
  float op = cov * .7;
  return vec4(body * op + (emit * cov + warm * halo * (.05 + scatter * .45)), op);
}
vec4 over(vec4 top, vec4 under) { return vec4(top.rgb + under.rgb * (1. - top.a), top.a + under.a * (1. - top.a)); }
void main() {
  float bl = max(0., dot(vRay, uLight));                     // how near this point sits to the light, seen from the camera
  scatter = pow(bl, 5.) * .7 + pow(bl, 30.) * 1.6;
  low = clamp(-vY / 45., 0., 1.);                            // strands lower down catch more of the light from below
  f = exp(-vDepth * uFog);                                   // fog: far strands sink into the warm haze
  float s = vUV.x, y = vUV.y;
  float tA = s * K + vTh, tB = tA + GROOVE;
  float fA = .5 + .5 * sin(tA), fB = .5 + .5 * sin(tB);      // 1 = turned toward the camera
  vec4 A = tube(y, tA, fA), B = tube(y, tB, fB);
  // base pairs: one every 0.34 units, spanning between the two backbones, faded out when sub-pixel
  float k = s / .34, fw = fwidth(k);
  float band = 1. - smoothstep(.16 - fw, .16 + fw, abs(fract(k) - .5) * 2. * .5);
  float yA = R * cos(tA), yB = R * cos(tB);
  float inside = step(min(yA, yB), y) * step(y, max(yA, yB));
  float rc = band * inside * (1. - smoothstep(.25, .6, fw)) * .55;
  vec4 Rg = vec4((cool * .9 + warm * (.1 + scatter * .5)) * rc * .7, rc * .5);
  vec4 col = fA > fB ? over(A, over(Rg, B)) : over(B, over(Rg, A));
  vec3 haze = mix(vec3(.05, .09, .17), warm * .55, clamp(scatter * .8 + low * .25, 0., 1.));
  col.rgb = mix(haze * col.a, col.rgb, f);
  gl_FragColor = col * vAlpha;                               // premultiplied, blended ONE / ONE_MINUS_SRC_ALPHA
}`;
const HOME_BG_VS = `varying vec2 vN; void main() { vN = position.xy; gl_Position = vec4(position.xy, .9999, 1.); }`;
const HOME_BG_FS = /* glsl */`
uniform vec3 uLight; uniform vec2 uTan; uniform float uTime;
varying vec2 vN;
void main() {
  vec3 ray = normalize(vec3(vN * uTan, -1.));
  float b = max(0., dot(ray, uLight));
  vec3 warm = vec3(1., .58, .24);
  vec3 col = mix(vec3(.02, .035, .07), vec3(.045, .08, .15), smoothstep(1., -.6, vN.y));
  float breathe = 1. + .05 * sin(uTime * .35);
  col += warm * (pow(b, 3.) * .16 + pow(b, 14.) * .4 + pow(b, 90.) * .9) * breathe;
  col += vec3(1., .9, .75) * pow(b, 600.) * 1.2;
  // dither so the long gradients don't band on 8-bit screens
  col += (fract(sin(dot(gl_FragCoord.xy, vec2(12.9898, 78.233))) * 43758.5453) - .5) / 255.;
  gl_FragColor = vec4(col, 1.);
}`;
const HOME_DUST_VS = /* glsl */`
attribute float aSeed;
uniform float uTime, uPx, uTravel, uDepth;
varying float vA; varying float vB;
void main() {
  vec3 p = position;
  p.z = mod(p.z + uTravel, uDepth) - uDepth + 6.;
  p += vec3(sin(uTime * .3 + aSeed * 9.), cos(uTime * .23 + aSeed * 7.), sin(uTime * .17 + aSeed * 5.)) * .8;
  vec4 mv = modelViewMatrix * vec4(p, 1.);
  float z = max(-mv.z, .1);
  gl_PointSize = clamp(.35 * uPx / z, 1., 6.);
  vA = smoothstep(2., 10., z) * smoothstep(uDepth, uDepth * .5, z) * (.4 + .6 * fract(aSeed * 13.7));
  vB = max(0., -p.y / 45.);
  gl_Position = projectionMatrix * mv;
}`;
const HOME_DUST_FS = `varying float vA; varying float vB;
void main() { vec2 c = gl_PointCoord - .5; float r = 1. - smoothstep(.1, .5, length(c));
  gl_FragColor = vec4(mix(vec3(.5, .7, 1.), vec3(1., .65, .3), clamp(vB, 0., 1.)) * r * vA * .55, 1.); }`;

function homeBuild(tier) {
  const T3 = THREE, Q = HOME_TIER[tier];
  const cv = document.createElement('canvas');
  cv.id = 'homeGl'; cv.setAttribute('aria-hidden', 'true');
  $('home').prepend(cv);
  const r = new T3.WebGLRenderer({ canvas: cv, antialias: false, alpha: false, powerPreference: 'low-power' });
  r.setClearColor(0x05080f, 1);
  const sc = new T3.Scene();
  const cam = new T3.PerspectiveCamera(60, 1, .5, HOME_DEPTH + 40);
  // one strand: a single flat ribbon along the helix axis; the helix itself is painted by the fragment shader
  const S = Q.seg, P = [], I = [];
  for (let i = 0; i <= S; i++) P.push(i / S, -1, i / S, 1);
  for (let i = 0; i < S; i++) { const a = i * 2; I.push(a, a + 1, a + 2, a + 1, a + 3, a + 2); }
  const g = new T3.InstancedBufferGeometry();
  g.setAttribute('aP', new T3.Float32BufferAttribute(P, 2));
  g.setAttribute('position', new T3.Float32BufferAttribute(new Float32Array(P.length / 2 * 3), 3));
  g.setIndex(I);
  const N = HOME_TIER.full.n;
  const base = [], A = new Float32Array(N * 4), B = new Float32Array(N * 4), C = new Float32Array(N * 4);
  let seed = 7; const rnd = () => ((seed = (seed * 16807) % 2147483647) / 2147483647);
  for (let i = 0; i < N; i++) {
    let x, y; do { x = (rnd() * 2 - 1) * 85; y = (rnd() * 2 - 1) * 60; } while (Math.hypot(x, y * 1.3) < 9);
    const u = rnd() * 2 - 1, ph = rnd() * 6.2832, sq = Math.sqrt(1 - u * u);
    let d = [sq * Math.cos(ph), u, sq * Math.sin(ph)];
    d[2] *= .7; const L = Math.hypot(...d); d = d.map(v => v / L);   // fewer strands pointing straight at the camera
    base.push({ x, y, z: rnd() * HOME_DEPTH, d, ph: rnd() * 6.2832, tw: (rnd() < .5 ? -1 : 1) * (.08 + rnd() * .14),
      ba: rnd() * 6.2832, bamp: 2 + rnd() * 7, j: .15 + rnd() * .25, w: rnd() * 100 });
  }
  const aA = new T3.InstancedBufferAttribute(A, 4), aB = new T3.InstancedBufferAttribute(B, 4), aC = new T3.InstancedBufferAttribute(C, 4);
  aA.setUsage(T3.DynamicDrawUsage); aB.setUsage(T3.DynamicDrawUsage); aC.setUsage(T3.DynamicDrawUsage);
  g.setAttribute('iA', aA); g.setAttribute('iB', aB); g.setAttribute('iC', aC);
  const U = { uTime: { value: 0 }, uLen: { value: HOME_LEN }, uPx: { value: 500 }, uMinPx: { value: 2.5 }, uFar: { value: HOME_DEPTH },
    uLight: { value: new T3.Vector3() }, uFog: { value: .0085 } };
  const mat = new T3.ShaderMaterial({ vertexShader: HOME_VS, fragmentShader: HOME_FS, uniforms: U, transparent: true, depthWrite: false, depthTest: false,
    blending: T3.CustomBlending, blendSrc: T3.OneFactor, blendDst: T3.OneMinusSrcAlphaFactor, side: T3.DoubleSide });
  const mesh = new T3.Mesh(g, mat); mesh.frustumCulled = false; sc.add(mesh);
  const bgU = { uLight: U.uLight, uTan: { value: new T3.Vector2(1, 1) }, uTime: U.uTime };
  const bg = new T3.Mesh(new T3.PlaneGeometry(2, 2), new T3.ShaderMaterial({ vertexShader: HOME_BG_VS, fragmentShader: HOME_BG_FS, uniforms: bgU, depthWrite: false, depthTest: false }));
  bg.frustumCulled = false; bg.renderOrder = -1; sc.add(bg);
  let dust = null; const dU = { uTime: U.uTime, uPx: U.uPx, uTravel: { value: 0 }, uDepth: { value: HOME_DEPTH } };
  if (Q.dust) {
    const dp = new Float32Array(Q.dust * 3), ds = new Float32Array(Q.dust);
    for (let i = 0; i < Q.dust; i++) { dp[i * 3] = (rnd() * 2 - 1) * 60; dp[i * 3 + 1] = (rnd() * 2 - 1) * 45; dp[i * 3 + 2] = rnd() * HOME_DEPTH; ds[i] = rnd(); }
    const dg = new T3.BufferGeometry(); dg.setAttribute('position', new T3.BufferAttribute(dp, 3)); dg.setAttribute('aSeed', new T3.BufferAttribute(ds, 1));
    dust = new T3.Points(dg, new T3.ShaderMaterial({ vertexShader: HOME_DUST_VS, fragmentShader: HOME_DUST_FS, uniforms: dU, transparent: true, depthWrite: false, depthTest: false,
      blending: T3.AdditiveBlending }));
    dust.frustumCulled = false; dust.renderOrder = 1; sc.add(dust);
  }
  const H = { r, sc, cam, g, mat, mesh, bg, dust, dU, U, bgU, base, A, B, C, aA, aB, aC, tier, n: Q.n, t: 0, travel: 0, last: 0, raf: 0, perf: [], drops: 0,
    light: new T3.Vector3(0, -.62, -1).normalize(), order: base.map((_, i) => i) };
  g.instanceCount = H.n;
  return H;
}
function homeResize() {
  const H = HOME.h; if (!H) return;
  const w = innerWidth, h = innerHeight, Q = HOME_TIER[H.tier];
  H.r.setPixelRatio(Math.min(window.devicePixelRatio || 1, Q.px));
  H.r.setSize(w, h, false);
  H.cam.aspect = w / h; H.cam.updateProjectionMatrix();
  const th = Math.tan(H.cam.fov * Math.PI / 360);
  H.bgU.uTan.value.set(th * H.cam.aspect, th);
  H.U.uPx.value = h * H.r.getPixelRatio() / (2 * th);   // pixels per world unit at distance 1
  if (reduceMotion) homeFrame(performance.now(), true);
}
function homeSetTier(tier) {
  const H = HOME.h, Q = HOME_TIER[tier];
  H.tier = tier; H.n = Q.n; H.g.instanceCount = Q.n;
  if (H.dust) H.dust.visible = Q.dust > 0;
  homeResize();
}
function homeFrame(now, once) {
  const H = HOME.h; if (!H) return;
  if (!once) H.raf = requestAnimationFrame(homeFrame);
  const dt = H.last ? Math.min(.05, (now - H.last) / 1000) : 0; H.last = now;
  if (!reduceMotion) { H.t += dt; H.travel += dt * HOME_SPEED; }
  const t = H.t, cam = H.cam;
  // a slow drift of the gaze so the flight doesn't feel like rails
  cam.position.set(Math.sin(t * .05) * 3, Math.sin(t * .037) * 2, 0);
  cam.rotation.set(Math.sin(t * .041) * .05, Math.sin(t * .029) * .07, Math.sin(t * .023) * .04);
  cam.updateMatrixWorld();
  H.U.uTime.value = t; H.dU.uTravel.value = H.travel;
  H.U.uLight.value.copy(H.light).transformDirection(cam.matrixWorldInverse);
  // recycle strands that have passed the camera, then sort far to near (the body blending needs it)
  const n = H.n, margin = HOME_LEN * .5 + 4, zs = H.zs || (H.zs = new Float32Array(H.base.length));
  for (let i = 0; i < n; i++) zs[i] = ((H.base[i].z + H.travel) % HOME_DEPTH) - HOME_DEPTH + margin;
  const ord = H.order.length === n ? H.order : (H.order = [...Array(n).keys()]);
  ord.sort((a, b) => zs[a] - zs[b]);
  for (let k = 0; k < n; k++) {
    const b = H.base[ord[k]], o = k * 4;
    H.A[o] = b.x; H.A[o + 1] = b.y; H.A[o + 2] = zs[ord[k]]; H.A[o + 3] = b.ph;
    H.B[o] = b.d[0]; H.B[o + 1] = b.d[1]; H.B[o + 2] = b.d[2]; H.B[o + 3] = b.tw;
    H.C[o] = b.ba; H.C[o + 1] = b.bamp; H.C[o + 2] = b.j; H.C[o + 3] = b.w;
  }
  H.aA.needsUpdate = H.aB.needsUpdate = H.aC.needsUpdate = true;
  const t0 = performance.now();
  H.r.render(H.sc, cam);
  if (once || reduceMotion) return;
  // step down if this device struggles: median frame-to-frame time over 40 frames, at most twice
  if (dt > 0 && H.drops < 2) {
    H.perf.push(dt * 1000);
    if (H.perf.length >= 40) {
      const med = H.perf.slice().sort((a, b) => a - b)[20]; H.perf.length = 0;
      const i = HOME_ORDER.indexOf(H.tier);
      if (med > 24 && i < 2) { H.drops++; homeSetTier(HOME_ORDER[i + 1]); } else H.drops = 2;
    }
  }
  H.cpu = performance.now() - t0;
}
function openHome() {
  if (HOME.open) return;
  HOME.open = true;
  const el = $('home');
  el.hidden = false; el.classList.remove('leaving');
  document.body.classList.add('home-open');
  try {
    HOME.h = homeBuild(QORDER.includes(state.quality) ? state.quality : 'standard');
    homeResize(); addEventListener('resize', homeResize);
    if (reduceMotion) homeFrame(performance.now(), true); else HOME.h.raf = requestAnimationFrame(homeFrame);
  } catch (e) { console.warn('home background unavailable', e); }   // no WebGL: the title still shows on the CSS gradient
  setTimeout(() => $('homeStart').focus({ preventScroll: true }), 50);
}
function closeHome(then) {
  if (!HOME.open) return;
  HOME.open = false;
  document.body.classList.remove('home-open');
  const el = $('home');
  el.classList.add('leaving');
  if (then) then();
  resize(); dirty = true;
  setTimeout(() => {
    if (HOME.open) return;
    el.hidden = true; el.classList.remove('leaving');
    const H = HOME.h; HOME.h = null;
    removeEventListener('resize', homeResize);
    if (H) {
      cancelAnimationFrame(H.raf);
      H.g.dispose(); H.mat.dispose(); H.bg.geometry.dispose(); H.bg.material.dispose();
      if (H.dust) { H.dust.geometry.dispose(); H.dust.material.dispose(); }
      H.r.dispose(); H.r.forceContextLoss(); H.r.domElement.remove();
    }
  }, reduceMotion ? 0 : 700);
}
(function homeInit() {
  const list = $('homeLessons');
  LESSONS.forEach(L => {
    const b = document.createElement('button');
    b.type = 'button'; b.className = 'home-lesson';
    b.innerHTML = `<b>${L.n}</b><span>${L.title}</span>`;
    b.addEventListener('click', () => closeHome(() => { showTab('learn'); setLesson(L.n); }));
    list.appendChild(b);
  });
  $('homeStart').addEventListener('click', () => closeHome(() => { showTab('learn'); setLesson(1); }));
  $('homeBtn').addEventListener('click', openHome);
  $('home').addEventListener('keydown', e => { if (e.key === 'Escape') closeHome(); });
  // the home screen greets a plain visit; deep links (#lesson-3, #kinesin …) go straight to their view
  if (!location.hash || location.hash === '#home') openHome();
})();
window.__dna.home = { open: openHome, close: closeHome, setTier: t => { if (HOME.h) { HOME.h.drops = 2; homeSetTier(t); } }, get h() { return HOME.h; } };
