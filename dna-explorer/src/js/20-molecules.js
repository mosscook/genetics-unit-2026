// ---------- molecules catalog ----------
const CAST = [
  ['Copying DNA (replication)', [
    ['Helicase', 0xff8f5a, 'Unzips the double helix by breaking the hydrogen bonds between base pairs.', '2GXA', 'Papillomavirus E1 helicase ring on single-stranded DNA', ['replicate', .12]],
    ['Topoisomerase', 0x9b8cff, 'Cuts and rejoins DNA to release the twisting strain that builds up ahead of the fork.', '1A36', 'Human topoisomerase I bound to DNA', ['replicate', .03]],
    ['Primase', 0xff6fb8, 'Writes a short RNA primer so DNA polymerase has a place to start.', '1DDE', 'E. coli DnaG primase core', ['replicate', .26]],
    ['DNA polymerase', 0x46d1c6, 'Reads the template and adds matching nucleotides, only in the 5′→3′ direction. It also proofreads.', '1T7P', 'T7 DNA polymerase on primer and template', ['replicate', .2]],
    ['Sliding clamp', 0xc9d4ff, 'A ring around the DNA that keeps polymerase from falling off, so it can copy thousands of bases.', '1AXC', 'Human PCNA clamp', ['replicate', .2]],
    ['DNA ligase', 0xffd166, 'Seals the nicks between Okazaki fragments into one continuous strand.', '1X9N', 'Human DNA ligase I wrapped around nicked DNA', ['replicate', .6]],
    ['Single-strand binding protein', 0x9aa8bf, 'Coats exposed single strands so they don\'t stick to themselves.', '1EYG', 'E. coli SSB bound to single-stranded DNA', null],
  ]],
  ['Reading DNA (transcription)', [
    ['RNA polymerase', 0x46d1c6, 'Opens a small bubble and builds messenger RNA from one strand of a gene.', '1I6H', 'Yeast RNA polymerase II copying DNA', ['transcribe', .25]],
    ['TATA-binding protein', 0x9aa8bf, 'Marks where many genes start by grabbing and sharply bending a TATA box.', '1YTB', 'Yeast TBP bent around a TATA box', null],
  ]],
  ['Packing DNA', [
    ['Histones (nucleosome)', 0x5b8cff, 'Eight histones form a spool. DNA wraps around it about 1.7 times.', '1KX5', 'Nucleosome core particle at 1.9 Å', ['pack', .45]],
  ]],
  ['Cutting and editing', [
    ['EcoRI', 0x46d1c6, 'A restriction enzyme bacteria use against viruses. It cuts at GAATTC and leaves sticky ends.', '1ERI', 'EcoRI bound to its DNA site', ['cut', .36]],
    ['Cas9 (CRISPR)', 0x4a8cff, 'Guided by an RNA, it cuts DNA at a matching 20-letter target next to a short NGG signal called the PAM. Both blades cut at once, leaving a blunt break.', '5F9R', 'Cas9 R-loop complex, primed to cut', ['crispr', .55]],
  ]],
  ['The protein from our gene', [
    ['Hemoglobin', 0xff8a8a, 'Carries oxygen in red blood cells. The HBB gene from Lessons 1 and 4 holds the instructions for its β chains.', '4HHB', 'Human hemoglobin: two α and two β chains', null],
  ]],
  ['Moving cargo', [
    ['Kinesin', 0x4a8cff, 'A motor made from two heavy chains and two light chains. It walks along microtubules, 8 nm per ATP, hauling cargo.', '4HNA', 'Human kinesin head on α–β tubulin', ['kinesin', .78]],
    ['Kinesin heads', 0x7cc4ff, 'The two heads and the start of the stalk that joins them.', '3KIN', 'Rat kinesin heads, X-ray', ['kinesin', .56]],
    ['Kinesin light chain', 0xff9f1c, 'Hooks the motor to its cargo.', '3ZFW', 'Light-chain cargo hook gripping a cargo peptide', ['kinesin', .66]],
  ]],
  ['Repairing DNA', [
    ['Photolyase', 0x9aa8bf, 'Uses blue light to undo thymine dimers, the kinks UV light puts in DNA.', '1TEZ', 'Photolyase holding a UV-damaged site', null],
    ['MutS', 0x9aa8bf, 'Scans for mismatched base pairs left behind by copying mistakes.', '1E3M', 'E. coli MutS on a G·T mismatch', null],
  ]],
];
(function renderCast() {
  $('castList').innerHTML = CAST.map(([title, items]) => `<section class="castgroup"><h3>${title}</h3>${items.map(([name, c, what, pdb, pdbNote, act]) => `
    <article class="mol"><header><h4><i style="background:${hex(c)}"></i>${name}</h4></header>
    <p>${what}</p><div class="acts"><button class="watch" type="button" data-mol="${pdb}">See it in 3D</button>${act ? `<button class="watch" type="button" data-proc="${act[0]}" data-p="${act[1]}">Watch it work</button>` : ''}</div><div class="meta"><span>${pdbNote}</span><a href="https://www.rcsb.org/structure/${pdb}" target="_blank" rel="noopener">PDB ${pdb}</a></div></article>`).join('')}</section>`).join('');
  $('castList').addEventListener('click', e => {
    const b = e.target.closest('.watch'); if (!b) return;
    if (b.dataset.mol) { openMol(b.dataset.mol); return; }
    startProc(b.dataset.proc, +b.dataset.p);
    if (window.matchMedia('(max-width: 860px)').matches) $('stage').scrollIntoView({ behavior: 'smooth' });
  });
})();


