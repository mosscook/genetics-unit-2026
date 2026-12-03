// ---------- lessons ----------
const VIEW_DEFS = {
  compare: { title: 'Two alleles, one gene', b: 'S' },
  third: { title: 'A third allele', b: 'C' },
  mutate: { title: 'Make your own mutation', b: 'M' },
  punnett: { title: 'Punnett square', b: 'S' },
};
const LESSONS = [
  { n: 1, title: 'Patterns of inheritance',
    intro: 'A gene can come in different versions called alleles. You get one copy of each gene from each parent.',
    cards: [
      { kind: '3D compare', t: 'Two alleles, one gene', d: 'The typical and sickle cell versions of the hemoglobin gene, side by side, letter by letter.', act: { view: 'compare' } },
      { kind: 'Activity', t: 'Punnett square', d: 'Pick two parents’ alleles and see each child’s chances of inheriting sickle cell.', act: { view: 'punnett' } },
    ] },
  { n: 2, title: 'Chromosomes and inheritance',
    intro: 'DNA is packed into chromosomes. Most of your cells have 46, in 23 pairs: one of each pair from each parent. The hemoglobin gene (HBB) is on chromosome 11.',
    cards: [
      { kind: 'Zoom', t: 'From DNA to the nucleus', d: 'Pull back from two base pairs to a whole nucleus, every step to scale, ending on both copies of chromosome 11.', act: { proc: 'zoom' } },
      { kind: 'Animation', t: 'Pack DNA into a chromosome', d: 'DNA winds around histone spools, the first step in folding 2 meters of DNA into chromosomes.', act: { proc: 'pack' } },
      { kind: 'Animation', t: 'Copy DNA before a cell divides', d: 'Each chromosome is copied so both new cells get a full set.', act: { proc: 'replicate', seq: 'gene' } },
    ],
    extra: `<div class="box"><h4>What\u2019s measured in the zoom</h4>
      <p><b>Measured:</b> the base pairs sit on the real path of DNA around a nucleosome, and the histones are real (<a href="https://www.rcsb.org/structure/1KX5" target="_blank" rel="noopener">PDB 1KX5</a>).</p>
      <p><b>Right size, arrangement made up:</b> everything after that. The chromatin chain is irregular and 5\u201324 nm thick, as 3D imaging of human nuclei found (Ou et al., <i>Science</i> 2017), not the tidy 30 nm coil many textbooks still show. Loop and territory sizes, the 46 territories (sized by each chromosome\u2019s length), about 10 nuclear pores per square micrometre, each 120 nm wide, and the 6 \u00b5m nucleus are typical values; where each piece sits is invented.</p></div>`,
    },
  { n: 3, title: 'Genetic coding and protein synthesis',
    intro: 'A gene spells out a protein in A, C, G and T. Cells copy it into RNA, then read it three letters (one codon) at a time.',
    cards: [
      { kind: '3D view', t: 'Base pairs up close', d: 'The real 1BNA crystal. Tap a base to see its partner and count hydrogen bonds.', act: { look: 'pairs' } },
      { kind: 'Animation', t: 'Read a gene', d: 'RNA polymerase copies a short gene into messenger RNA, then the codons are decoded into a protein.', act: { proc: 'transcribe', seq: 'gene' } },
      { kind: '3D molecule', t: 'Proteins are molecules too', d: 'The real EcoRI protein gripping DNA, atom by atom. Compare what each is made of.', act: { mol: '1ERI' } },
      { kind: 'Animation', t: 'Read the hemoglobin gene', d: 'The same process on the first 60 letters of the real HBB gene.', act: { proc: 'transcribe', seq: HBB.long } },
      { kind: 'Reference', t: 'Four ways to read the code', d: 'The codon wheel, the textbook table, two-letter patterns and a lookup by amino acid. Decode the GENETICS gene by hand.', act: { code: 'wheel', src: 'gene' } },
      { kind: 'Animation', t: 'Four genes, one machine', d: 'Genes on four chromosomes are read and translated into the parts of kinesin, a motor that walks along a track carrying cargo.', act: { proc: 'kinesin' } },
    ],
    extra: `<div class="box"><h4>What\u2019s measured in the kinesin animation</h4>
      <p><b>Measured</b> (one ball per amino acid, where X-ray crystallography put it): the motor heads sitting on α- and β-tubulin (<a href="https://www.rcsb.org/structure/4HNA" target="_blank" rel="noopener">4HNA</a>, human kinesin on sheep tubulin) and the light chain\u2019s cargo hook (<a href="https://www.rcsb.org/structure/3ZFW" target="_blank" rel="noopener">3ZFW</a>, from KLC2, a sister gene of KLC1). The track is that same tubulin pair repeated in 13 strands, every 8 nm.</p>
      <p><b>Drawn to known size</b>, not measured: the 70 nm stalk, the part of each light chain that holds the stalk, the cargo bubble and the ribosomes. Chromosomes are icons, but each gene sits at its real position along its chromosome.</p>
      <p><b>The walk is real:</b> 8 nm and one ATP per step, hand over hand (Yildiz et al., <i>Science</i> 2004).</p></div>`,
    },
  { n: 4, title: 'Trait variations',
    intro: 'Mutations are changes in DNA, and they create new alleles. Some change a protein and a trait. Many change nothing at all.',
    cards: [
      { kind: '3D compare', t: 'One letter, a different trait', d: 'HbA vs HbS: one changed letter swaps one amino acid and causes sickle cell disease.', act: { view: 'compare' } },
      { kind: '3D compare', t: 'A third allele: hemoglobin C', d: 'HbC changes the same codon in a different way.', act: { view: 'third' } },
      { kind: 'Activity', t: 'Make your own mutation', d: 'Change any letter of the hemoglobin gene and see what happens to the protein.', act: { view: 'mutate' } },
      { kind: 'Activity', t: 'How forgiving is the code?', d: 'All nine one-letter changes to GAG, the codon sickle cell changes, and what each would make.', act: { code: 'patterns', codon: 'GAG', src: 'hbs', pat: 'typo' } },
      { kind: '3D molecule', t: 'Where the change lands', d: 'The real hemoglobin protein, with position 6 of each β chain highlighted.', act: { mol: '4HHB', hl: [{ c: 'B', r: 6 }, { c: 'D', r: 6 }] } },
      { kind: 'Animation', t: 'One letter, a whole population', d: 'Why some adults can drink milk: one letter in a gene switch, followed from a base pair to the gut, a lifetime, 10,000 years and a world map.', act: { proc: 'lactase' } },
      { kind: 'Animation \u00b7 damage', t: 'Sunlight welds two letters', d: 'UV light bonds a T to the C beside it. Watch repair cut it out, then replay it with copying first: C becomes T.', act: { proc: 'uv' } },
      { kind: 'Animation \u00b7 damage', t: 'Radiation changes a letter', d: 'An X-ray splits water, and the fragment adds an oxygen to a G. Copying turns G into T and makes a stop codon.', act: { proc: 'oxidize' } },
      { kind: 'Animation \u00b7 damage', t: 'Smoke sticks to a letter', d: 'A chemical from cigarette smoke bonds to a G. Copying puts the wrong partner across from it: G becomes T.', act: { proc: 'smoke' } },
      { kind: 'Animation \u00b7 damage', t: 'Radiation breaks the strands', d: 'One broken strand is sealed with nothing lost. Two broken strands are joined, but two letters go missing.', act: { proc: 'breaks' } },
    ],
    extra: `<div class="box"><h4>What\u2019s measured in the milk story</h4>
      <p><b>DNA:</b> the real 28 letters of human chromosome 2 around \u221213,910 (GRCh38 chr2:135,851,064\u2013135,851,091, read in the lactase gene\u2019s direction). The C\u2192T change is rs4988235.</p>
      <p><b>Switch:</b> in lab-grown gut cells the T version turns the lactase gene up, and Oct-1 binds it more strongly (Olds &amp; Sibley 2003; Lewinsky et al. 2005). Oct-1\u2019s shape and the DNA loop are simplified.</p>
      <p><b>Map:</b> share of gene copies with T in the 1000 Genomes Project (via Ensembl). A few groups were sampled away from home, such as people of Mexican ancestry in Los Angeles; they are drawn at their home region. In the Americas the T comes mostly from European ancestry. Other switch letters: Maasai, \u221214,010 C, 58% (Wagh et al. 2012); Saudi Arabia, \u221213,915 G, 57% (Enattah et al. 2008); southern Oman, 72% (Al-Abri et al. 2012).</p>
      <p><b>Over time:</b> the curve is a model, not measurements: a 4% advantage per generation (Enattah et al. 2008\u2019s estimate), 28-year generations, starting rare 7,500 years ago. Ancient DNA shows early European farmers almost never had the T (Burger et al. 2007) and that it became common from the Bronze Age on. Milking began in Southwest Asia about 10,500 years ago.</p>
      <p><b>Why it spread</b> is still debated. One recent idea: people drank milk anyway, and during famines and disease outbreaks lactose intolerance could turn deadly (Evershed et al. 2022).</p>
      <p><b>Lifetime chart:</b> a simplified shape. When lactase drops varies from person to person.</p>
      <p class="cite"><a href="https://www.ensembl.org/Homo_sapiens/Variation/Population?v=rs4988235" target="_blank" rel="noopener">Ensembl rs4988235</a> \u00b7 <a href="https://www.nature.com/articles/s41586-022-05010-7" target="_blank" rel="noopener">Evershed et al. 2022</a> \u00b7 <a href="https://pubmed.ncbi.nlm.nih.gov/17159977/" target="_blank" rel="noopener">Tishkoff et al. 2007</a> \u00b7 <a href="https://pubmed.ncbi.nlm.nih.gov/16301215/" target="_blank" rel="noopener">Lewinsky et al. 2005</a> \u00b7 <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC2253962" target="_blank" rel="noopener">Enattah et al. 2008</a></p></div>
      <div class="box"><h4>What\u2019s measured in the damage animations</h4>
      <p><b>The DNA</b> is the app\u2019s GENETICS gene, not a human gene, so the protein change is easy to read. The kinds of change are real: sunlight leaves C\u2192T changes next to another C or T, oxidized G and the benzo[a]pyrene adduct both leave G\u2192T, and joining a broken double strand often loses a few letters.</p>
      <p><b>Simplified:</b> the weld, the extra oxygen and the smoke molecule are drawn at about the right size and place, but the DNA around them isn\u2019t bent as the real structures are. Proteins are simple shapes. In human cells the piece cut out around a UV weld is about 24\u201332 letters long. The welded C first changes into U, which pairs with A. Benzo[a]pyrene sticks to DNA only after the body\u2019s own enzymes change it.</p>
      <p><b>Copying is shown twice in a row</b>, and only one of the two new DNA molecules is followed each time. A mutation needs two copies: the first puts in a wrong partner, the second makes the wrong pair permanent.</p>
      <p><b>Repair wins most of the time.</b> Each cell has tens of thousands of damaged spots every day, mostly from its own chemistry, and nearly all of them are fixed correctly. Bacteria, plants and many animals also have photolyase, which uses blue light to undo UV welds (see Molecules \u2192 Photolyase). Humans don\u2019t.</p>
      <p class="cite"><a href="https://doi.org/10.1038/362709a0" target="_blank" rel="noopener">Lindahl 1993</a> \u00b7 <a href="https://www.nature.com/articles/nature12477" target="_blank" rel="noopener">Alexandrov et al. 2013 (mutation fingerprints)</a> \u00b7 <a href="https://pubmed.ncbi.nlm.nih.gov/8832894/" target="_blank" rel="noopener">Denissenko et al. 1996 (benzo[a]pyrene and p53)</a></p></div>` },
  { n: 5, title: 'Genetic technologies',
    intro: 'Scientists cut, copy, read and edit DNA, often using the same molecules cells use.',
    cards: [
      { kind: 'Animation', t: 'Cut DNA with EcoRI', d: 'A restriction enzyme cuts at GAATTC and leaves sticky ends that can be pasted to other DNA.', act: { proc: 'cut', seq: 'gene' } },
      { kind: 'Animation', t: 'Cut DNA with CRISPR\u2013Cas9', d: 'A guide RNA aims Cas9 at any 20 letters you like, as long as a PAM follows. Built from five real Cas9 structures.', act: { proc: 'crispr', seq: 'cas9' } },
    ],
    extra: `<div class="box"><h4>Reading the Cas9 colors</h4>
      <div class="legend"><span><i style="background:#4a8cff"></i>REC · holds the guide</span><span><i style="background:#ff9f1c"></i>RuvC · blade 1</span><span><i style="background:#ff5a5f"></i>HNH · blade 2</span><span><i style="background:#b08cff"></i>PI · reads the PAM</span><span><i style="background:#4fd6c2"></i>bridge helix</span></div>
      <p>Every ball is one amino acid, placed where crystallography measured it. The four poses are real structures; only the movement between them is filled in.</p>
      <p class="cite">Apo <a href="https://www.rcsb.org/structure/4CMP" target="_blank" rel="noopener">4CMP</a> → guide loaded <a href="https://www.rcsb.org/structure/4ZT0" target="_blank" rel="noopener">4ZT0</a> → target bound <a href="https://www.rcsb.org/structure/4OO8" target="_blank" rel="noopener">4OO8</a> → R-loop <a href="https://www.rcsb.org/structure/5F9R" target="_blank" rel="noopener">5F9R</a>. 4OO8 is the nuclease-dead D10A/H840A variant, which is why it can sit on DNA without cutting.</p></div>
      <div class="box"><h4>Real world: editing blood cells</h4><p>In December 2023 the FDA approved Casgevy, the first medicine made with CRISPR gene editing.</p>
      <p>It does <b>not</b> repair the sickle cell letter. Instead it cuts a switch called the BCL11A enhancer, at the spot where a protein named GATA1 normally lands. Breaking that landing pad turns BCL11A down, and BCL11A is what shuts off fetal hemoglobin after birth. Turn it down and the patient’s own blood cells start making fetal hemoglobin again — which does not sickle.</p>
      <p class="cite"><a href="https://www.fda.gov/news-events/press-announcements/fda-approves-first-gene-therapies-treat-patients-sickle-cell-disease" target="_blank" rel="noopener">FDA announcement</a> · mechanism from the <a href="https://www.fda.gov/media/174615/download" target="_blank" rel="noopener">Casgevy label</a></p></div>` },
];
const PHENO = { AA: ['typical', 'typical hemoglobin'], AS: ['trait', 'sickle cell trait (carrier, usually healthy)'], SS: ['disease', 'sickle cell disease'] };

function buildView() {
  if (state.view === 'mol') { M = newModel('mol', ''); return; }
  const v = VIEW_DEFS[state.view];
  buildAlleles([{ key: 'A', seq: HBB.A, y: 17 }, { key: v.b, seq: v.b === 'M' ? state.mutSeq : HBB[v.b], y: -17 }]);
}
function leaveView() { if (state.view) { state.view = null; state.card = null; markCards(); } }
function markCards() { document.querySelectorAll('.vcard').forEach(b => b.setAttribute('aria-pressed', String(state.card === state.lesson + '-' + b.dataset.card))); }
function setSequence(s) { s = PRESETS[s] || s; state.seq = s; seqInput.value = s; validateSeq(); }
function openView(id) {
  if (state.proc) endProcUI();
  state.view = id;
  if (state.scheme !== 'base') { state.scheme = 'base'; setSeg('schemeSeg', 'base'); updateLegend(); }
  setSeg('srcSeg', '');
  rebuild();
}
function runCard(n, i) {
  const a = LESSONS[n - 1].cards[i].act;
  if (a.mol) openMol(a.mol, a.hl);
  else if (a.view) openView(a.view);
  else if (a.proc) { if (a.seq) setSequence(a.seq); startProc(a.proc); }
  else if (a.code) openCode(a);
  else if (a.look === 'pairs') {
    if (state.proc) endProcUI();
    state.view = null; state.source = 'crystal'; setSeg('srcSeg', 'crystal'); $('buildBox').hidden = true;
    state.style = 'ball'; setSeg('styleSeg', 'ball'); $('schemeSeg').querySelector('[data-v="element"]').disabled = false;
    state.scheme = 'base'; setSeg('schemeSeg', 'base'); updateLegend();
    state.hb = state.labels = true; $('tgHb').checked = $('tgLbl').checked = true;
    rebuild(); select(M.S1[1]);
  }
  state.card = n + '-' + i; markCards();
  try { history.replaceState(null, '', '#lesson-' + n); } catch (e) { /* hash optional */ }
}
function setLesson(n) { state.lesson = n; setSeg('lessonSeg', String(n)); renderLesson(); }
segInit('lessonSeg', 'lesson', v => setLesson(+v));
function renderLesson() {
  const L = LESSONS[state.lesson - 1];
  $('lessonBody').innerHTML = `<div class="lessonhead"><span class="eyebrow">Lesson ${L.n} of 5</span><h3>${L.title}</h3><p>${L.intro}</p></div>
    <div class="vcards">${L.cards.map((c, i) => `<button type="button" class="vcard" data-card="${i}" aria-pressed="false"><span class="kind">${c.kind}</span><b>${c.t}</b><span>${c.d}</span></button>`).join('')}</div>
    <div id="viewPanel" class="vpanel"></div>${L.extra || ''}`;
  markCards(); renderViewPanel();
}
$('lessonBody').addEventListener('click', e => {
  const c = e.target.closest('.vcard'); if (c) { runCard(state.lesson, +c.dataset.card); return; }
  const g = e.target.closest('[data-g]');
  if (g) { state.punnett[g.closest('[data-parent]').dataset.parent] = g.dataset.g; renderViewPanel(); return; }
  const a = e.target.closest('[data-act]'); if (!a) return;
  if (a.dataset.act === 'hbmol') { openMol('4HHB', [{ c: 'B', r: 6 }, { c: 'D', r: 6 }], state.view); return; }
  if (a.dataset.act === 'back') { openView(state.molBack || 'compare'); return; }
  if (a.dataset.act === 'reset') state.mutSeq = HBB.A;
  if (a.dataset.act === 'random') {
    const k = 3 + Math.floor(Math.random() * (HBB.A.length - 3)), cur = state.mutSeq[k];
    const nb = 'ACGT'.replace(cur, '')[Math.floor(Math.random() * 3)];
    state.mutSeq = state.mutSeq.slice(0, k) + nb + state.mutSeq.slice(k + 1);
  }
  const phi = M.phi; rebuild(true); M.phi = phi; layoutAlleles(); touch();
});
function mutateAt(k) {
  const s = state.mutSeq, nb = 'ACGT'[('ACGT'.indexOf(s[k]) + 1) % 4];
  state.mutSeq = s.slice(0, k) + nb + s.slice(k + 1);
  const phi = M.phi; rebuild(true); M.phi = phi; layoutAlleles(); touch();
}
function renderViewPanel() {
  const el = $('viewPanel'); if (!el) return;
  const v = state.view, here = LESSONS[state.lesson - 1].cards.some(c => c.act.view === v || (v === 'mol' && c.act.mol === state.molId) || (v === 'mol' && state.molBack && c.act.view === state.molBack));
  if (v === 'mol' && here) { el.innerHTML = molInfoHTML(); return; }
  if (!v || !M || M.kind !== 'alleles' || !here) { el.innerHTML = ''; return; }
  el.innerHTML = v === 'punnett' ? punnettHTML() : compareHTML(v);
}
const aaName = a => a === '*' ? 'STOP' : `${AA_FULL[a]} (${AA3[a]})`;
function mutType(ch) {
  const A = ch.from.aa, B = ch.to.aa;
  if (ch.i === 0 && A === 'M' && B !== 'M') return ['start', 'Start lost', 'The start codon ATG is gone, so a ribosome can’t begin reading here. No protein is made.'];
  if (A === B) return ['silent', 'Silent', `Still codes for ${aaName(A)}, so the protein doesn’t change.`];
  if (B === '*') return ['nonsense', 'Nonsense', `${aaName(A)} becomes STOP. The ribosome quits after ${ch.i} amino acids instead of 147.`];
  if (A === '*') return ['missense', 'Stop lost', 'The stop codon became an amino acid, so the protein runs on too long.'];
  return ['missense', 'Missense', `${aaName(A)} becomes ${aaName(B)}. One amino acid in the protein changes.`];
}
function compareHTML(v) {
  const ca = codonsOf(M.dups[0].seq), cb = codonsOf(M.dups[1].seq);
  const changes = ca.map((c, i) => ({ i, from: c, to: cb[i] })).filter(ch => ch.from.c !== ch.to.c);
  const nameB = ALLELES[M.dups[1].key].name;
  let h = '';
  if (v === 'mutate') h += `<div class="box"><h4>Your turn</h4><p>Tap any letter in the <b>Yours</b> row of the sequence strip, under the 3D view, to change it. Then check the protein row.</p>
    <div class="row"><button class="chip" type="button" data-act="random">Random mutation</button><button class="chip" type="button" data-act="reset">Reset to HbA</button></div></div>`;
  h += `<div class="box"><h4>HbA vs ${nameB}: ${M.N - M.diffs.length} of ${M.N} letters match</h4>`;
  if (!changes.length) h += '<p>These two alleles are identical in this stretch.</p>';
  changes.forEach(ch => {
    const [cls, label, text] = mutType(ch);
    h += `<div class="chg"><div><span class="pill ${cls}">${label}</span><span class="mono">Codon ${ch.i + 1}: ${ch.from.c} → ${ch.to.c}</span></div><div>${text}${ch.i === 6 ? ' Doctors call this position 6, because the first amino acid (methionine) is trimmed off the finished protein.' : ''}</div></div>`;
  });
  h += '</div>';
  if (v !== 'mutate') h += `<div class="box"><h4>See it in the protein</h4><p>HBB holds the instructions for the β chains of hemoglobin. See where amino acid 6 sits in the real protein.</p><div class="row"><button class="chip" type="button" data-act="hbmol">Show hemoglobin in 3D</button></div></div>`;
  if (v === 'compare') h += `<div class="box"><h4>What it does</h4><p>Valine repels water, and glutamic acid doesn’t. When oxygen is low, hemoglobin S molecules stick together into long fibers. The fibers bend red blood cells into a stiff sickle shape that can block small blood vessels.</p></div>
    <div class="box"><h4>Two copies, three outcomes</h4><p>Everyone has two copies of HBB, one from each parent. Two HbS copies cause sickle cell disease. One HbA and one HbS (sickle cell trait) make both kinds of hemoglobin and are usually healthy.</p><p>People with sickle cell trait are also better protected from severe malaria, which is why HbS is common where malaria is.</p></div>`;
  if (v === 'third') h += `<div class="box"><h4>Same codon, different change</h4><p>HbS changes the middle letter of codon 7 (GAG → GTG). HbC changes the first letter (GAG → AAG), which gives lysine instead.</p><p>Hemoglobin C can form crystals in red blood cells and causes mild anemia. A person with one HbS and one HbC allele has HbSC disease, a form of sickle cell disease.</p><p>One gene can have many alleles. Hundreds of HBB variants have been found.</p></div>`;
  return h;
}
function punnettHTML() {
  const { p1, p2 } = state.punnett;
  const lab = a => `Hb<sup>${a}</sup>`;
  const pick = (id, cur, name) => `<div class="group"><h2>${name}</h2><div class="seg geno" data-parent="${id}">${['AA', 'AS', 'SS'].map(g => `<button type="button" data-g="${g}" aria-pressed="${g === cur}">${lab(g[0])}${lab(g[1])}</button>`).join('')}</div></div>`;
  const kids = [];
  let grid = `<div class="punnett"><div></div>${[...p2].map(a => `<div class="h">${lab(a)}</div>`).join('')}`;
  [...p1].forEach(x => {
    grid += `<div class="h">${lab(x)}</div>`;
    [...p2].forEach(y => { const g = [x, y].sort().join(''); kids.push(g); grid += `<div class="cell g-${g}">${lab(g[0])}${lab(g[1])}<small>${PHENO[g][0]}</small></div>`; });
  });
  grid += '</div>';
  const res = ['AA', 'AS', 'SS'].map(g => [g, kids.filter(k => k === g).length]).filter(([, c]) => c)
    .map(([g, c]) => `<div><b>${c * 25}%</b><span>${lab(g[0])}${lab(g[1])} · ${PHENO[g][1]}</span></div>`).join('');
  return `<div class="box">${pick('p1', p1, 'Parent 1')}${pick('p2', p2, 'Parent 2')}</div>
    <div class="box"><h4>Possible children</h4><p>Parent 1’s two alleles run down the side and parent 2’s across the top. Each box is one equally likely child.</p>${grid}<div class="results">${res}</div></div>
    <div class="box"><h4>Why it works</h4><p>Each parent passes on one of their two HBB copies, chosen by chance. Every child is a fresh draw, so the chances are the same for each child.</p>
    <p>A person with Hb<sup>A</sup>Hb<sup>S</sup> makes both kinds of hemoglobin. Both alleles show up, so they are <b>codominant</b>.</p></div>`;
}

