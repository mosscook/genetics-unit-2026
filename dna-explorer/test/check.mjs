// Runs before every deploy (wrangler [build]). No browser needed: checks that the build parses,
// every file the page asks for exists, and every protein the code names has a data file.
import { readFileSync, readdirSync, existsSync } from 'node:fs';
import { execFileSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';

const root = join(dirname(fileURLToPath(import.meta.url)), '..');
const pub = join(root, 'public');
let fails = 0;
const ok = (cond, msg) => { if (!cond) { fails++; console.error('FAIL', msg); } };

// 1. the built bundle and the vendored three.js parse as modules
for (const f of ['app.js', 'vendor/three.module.js', 'vendor/three.core.js', 'vendor/addons/controls/OrbitControls.js']) {
  const p = join(pub, f);
  ok(existsSync(p), `${f} exists`);
  try { execFileSync(process.execPath, ['--check', '--input-type=module'], { input: readFileSync(p) }); }
  catch (e) { ok(false, `${f} parses: ${e.stderr}`); }
}

// 2. local files the page references
const html = readFileSync(join(pub, 'index.html'), 'utf8');
for (const m of html.matchAll(/(?:src|href)="\.\/([^"]+)"/g)) ok(existsSync(join(pub, m[1])), `index.html → ${m[1]}`);
const map = JSON.parse(html.match(/<script type="importmap">([\s\S]*?)<\/script>/)[1]).imports;
ok(existsSync(join(pub, map.three)), `importmap three → ${map.three}`);

// 3. every PDB id the app can load has a data file, and every data file is valid JSON
const app = readFileSync(join(pub, 'app.js'), 'utf8');
const files = new Set(readdirSync(join(pub, 'proteins')).map(f => f.replace('.json', '')));
const ids = new Set([...app.matchAll(/'([0-9][A-Z0-9]{3})'/g)].map(m => m[1]).filter(id => /[A-Z]/.test(id)));
for (const id of ids) if (app.includes(`'${id}': {`) || app.includes(`'${id}', '`) || app.includes(`, '${id}',`)) ok(files.has(id), `protein ${id} has proteins/${id}.json`);
for (const f of files) {
  try { const j = JSON.parse(readFileSync(join(pub, 'proteins', `${f}.json`), 'utf8')); ok(j.xyz && j.chains, `${f}.json has coordinates and chains`); }
  catch (e) { ok(false, `${f}.json parses`); }
}

if (fails) { console.error(`${fails} check(s) failed`); process.exit(1); }
console.log(`ok: bundle, vendor, ${files.size} proteins, ${[...html.matchAll(/(?:src|href)="\.\//g)].length} local links`);
