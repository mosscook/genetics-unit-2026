// ---------- state ----------
const state = {
  source: 'crystal', seq: PRESETS.gene, style: 'ball', scheme: 'base',
  hb: true, labels: true, axis: false, spin: !reduceMotion,
  sel: null, proc: null, quality: guessTier(), autoQuality: true,
  view: null, lesson: 1, card: null, mutSeq: HBB.A, punnett: { p1: 'AS', p2: 'AS' },
  protMode: 'ribbon', psel: null, codonGap: 0, molId: null, molHL: null, molPV: null, molBack: null,
};

// ---------- three setup ----------
const canvas = document.getElementById('gl');
const view = document.getElementById('view');
const renderer = new THREE.WebGLRenderer({ canvas, antialias: guessTier() === 'full', alpha: true });
// three r152+ manages colour spaces and r155+ uses physical light units. Every colour and light level in this
// app was tuned on r128, so keep r128's pipeline: hex colours used as-is, linear output, legacy light scale.
THREE.ColorManagement.enabled = false;
renderer.outputColorSpace = THREE.LinearSRGBColorSpace;
const LEGACY_LIGHT = Math.PI;
function applyPixelRatio() {
  renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, QUAL[state.quality].px));
  dirty = true;
}
const scene = new THREE.Scene();
const camera = new THREE.PerspectiveCamera(35, 1, 1, 6000);
scene.add(camera);
scene.add(new THREE.HemisphereLight(0xe2ebff, 0x1c2538, 0.85 * LEGACY_LIGHT));
const key = new THREE.DirectionalLight(0xffffff, 0.8 * LEGACY_LIGHT);
key.position.set(60, 120, 160);
camera.add(key);
const rim = new THREE.DirectionalLight(0x9fc4ff, 0.25 * LEGACY_LIGHT);
rim.position.set(-120, -40, -60);
camera.add(rim);
const root = new THREE.Group();
scene.add(root);
const controls = new THREE.OrbitControls(camera, canvas);
controls.enableDamping = false;
controls.rotateSpeed = 0.8;
controls.minDistance = 15;
controls.maxDistance = 2500;

let dirty = true, needSync = true;
const touch = () => { needSync = true; dirty = true; };
controls.addEventListener('change', () => { dirty = true; });
controls.addEventListener('start', () => { if (!(state.proc && state.proc.camDirect)) autoFrame = false; });

// ---------- temp objects ----------
const _m = new THREE.Matrix4(), _m2 = new THREE.Matrix4(), _q = new THREE.Quaternion();
const _v1 = new THREE.Vector3(), _v2 = new THREE.Vector3(), _v3 = new THREE.Vector3(), _s = new THREE.Vector3();
const UP = new THREE.Vector3(0, 1, 0);
const ZERO = new THREE.Matrix4().makeScale(0, 0, 0);
const FLIP = new THREE.Matrix4().makeScale(1, -1, -1);
const R_AX = new THREE.Matrix4().makeBasis(new THREE.Vector3(0, 0, -1), new THREE.Vector3(0, 1, 0), new THREE.Vector3(1, 0, 0));
const clamp = (x, a = 0, b = 1) => Math.min(b, Math.max(a, x));
const smooth = (a, b, x) => { const t = clamp((x - a) / (b - a)); return t * t * (3 - 2 * t); };
const ease = t => { t = clamp(t); return t < .5 ? 2 * t * t : 1 - Math.pow(-2 * t + 2, 2) / 2; };
const lerp = (a, b, t) => a + (b - a) * t;

