// Joins src/ into public/app.js. The app is one module scope split across numbered files, so the
// parts are concatenated in filename order (like the single <script> it grew out of), not imported.
// Edit src/, never public/app.js.
import { readFileSync, writeFileSync, readdirSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';

const here = dirname(fileURLToPath(import.meta.url));
const src = join(here, 'src');
const parts = readdirSync(join(src, 'js')).filter(f => f.endsWith('.js')).sort();
const data = { DNA_DATA: 'dna', CAS9_DATA: 'cas9', KIN_DATA: 'kinesin' };

let out = `// Built by build.mjs from src/ — edit those files, not this one.
import * as T from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
const THREE = { ...T, OrbitControls };
`;
for (const [name, file] of Object.entries(data)) {
  const json = readFileSync(join(src, 'data', `${file}.json`), 'utf8').trim();
  JSON.parse(json);                                   // fail the build on bad data, not the page
  out += `const ${name} = ${json};\n`;
}
for (const f of parts) out += `\n// ===== src/js/${f} =====\n` + readFileSync(join(src, 'js', f), 'utf8');
writeFileSync(join(here, 'public', 'app.js'), out);
console.log(`public/app.js: ${parts.length} parts, ${(out.length / 1024).toFixed(0)} KB`);
