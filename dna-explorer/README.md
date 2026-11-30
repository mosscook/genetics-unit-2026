# DNA Explorer

An interactive 3D model of DNA and the proteins that work on it, for an 8th-grade genetics unit. Students rotate real molecules, watch processes play out (replication, transcription, cutting, CRISPR, packing, a motor protein walking, a zoom from base pairs to a whole nucleus, lactase persistence), and work through lesson cards for each of the five lessons.

Every structure that can be measured comes from the Protein Data Bank; anything drawn to known size rather than measured is labelled as such in the app's "What's measured" boxes.

## Run it locally

```sh
cd dna-explorer
npm install          # only needed for wrangler
npm run build        # joins src/ into public/app.js
npx wrangler dev     # or serve public/ with any static server
```

## How it's put together

- `src/js/*.js`: the app, split into numbered parts that share one module scope. `build.mjs` joins them in filename order into `public/app.js`, which is generated and not committed. Edit `src/`, not `public/app.js`.
- `src/data/*.json`: data built into the app: the 1BNA crystal and base templates (`dna`), Cas9's four measured poses (`cas9`), and the kinesin and tubulin Cα traces (`kinesin`).
- `public/proteins/<PDB id>.json`: atom-level structures loaded on demand (19 of them), made by `tools/prep_proteins.py` from RCSB biological-assembly files.
- `public/vendor/`: three.js 0.187, minified ES modules, loaded through the import map in `index.html`. No CDN, so school web filters can't block it.
- `public/index.html`, `public/css/app.css`: the page shell and styles.
- `tools/`: the Python scripts that turned PDB files into the data above.

The renderer keeps three.js r128's colour and lighting behaviour (colour management off, linear output, light intensities × π), because every colour in the app was tuned on r128. Upgrading from r128 to 0.187 was checked scene by scene against the old version.

## Deploys

Cloudflare Workers builds and deploys on every push to `main` (project root: `dna-explorer`). `wrangler.toml` runs `npm run build && npm test` first; if either fails, nothing is deployed. `test/check.mjs` checks that the bundle and three.js parse, every local file the page links exists, and every protein the code names has a data file.
