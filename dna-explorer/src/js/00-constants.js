const D = DNA_DATA;
const RISE = D.rise, TW = D.twist * Math.PI / 180;
const COMP = { A: 'T', T: 'A', G: 'C', C: 'G' };
const RNA_OF = { A: 'A', T: 'U', G: 'G', C: 'C' };
const PURINE = { A: 1, G: 1 };
const BASE_INFO = {
  A: ['Adenine', 'purine', 'two rings'], G: ['Guanine', 'purine', 'two rings'],
  C: ['Cytosine', 'pyrimidine', 'one ring'], T: ['Thymine', 'pyrimidine', 'one ring'], U: ['Uracil', 'pyrimidine', 'one ring'],
};
const COL = {
  base: { A: 0x3fbf6f, C: 0x4a8cff, G: 0xf2b632, T: 0xff5a5f, U: 0xd77bff },
  elem: { C: 0xa9b3bf, N: 0x5b7cff, O: 0xff4d4d, P: 0xff9f1c, S: 0xffd34d, X: 0xd0d0d0 },
  part: { phosphate: 0xff9f1c, sugar: 0xc7d2fe, base: 0x4fd6c2 },
  strand: { S1: 0x7cc4ff, S2: 0xffb86b, N1: 0x8ee6a8, N2: 0x8ee6a8, RNA: 0xd77bff, primer: 0xff6fb8 },
  neutral: 0x8592a8,
};
const VDW = { C: 1.7, N: 1.55, O: 1.52, P: 1.8, S: 1.8, X: 1.7 };
const PHOS = new Set(['P', 'OP1', 'OP2', "O5'", "O3'"]);
const SUGAR = new Set(["C1'", "C2'", "C3'", "C4'", "C5'", "O4'", "O2'"]);
const BACKBONE = [['P','OP1'],['P','OP2'],['P',"O5'"],["O5'","C5'"],["C5'","C4'"],["C4'","O4'"],["C4'","C3'"],["C3'","O3'"],["C3'","C2'"],["C2'","C1'"],["C1'","O4'"]];
const PUR = [['N9','C8'],['C8','N7'],['N7','C5'],['C5','C6'],['C6','N1'],['N1','C2'],['C2','N3'],['N3','C4'],['C4','C5'],['C4','N9']];
const PYR = [["C1'",'N1'],['N1','C2'],['C2','O2'],['C2','N3'],['N3','C4'],['C4','C5'],['C5','C6'],['C6','N1']];
const BASEBONDS = {
  A: [["C1'",'N9'], ...PUR, ['C6','N6']],
  G: [["C1'",'N9'], ...PUR, ['C6','O6'], ['C2','N2']],
  C: [...PYR, ['C4','N4']],
  T: [...PYR, ['C4','O4'], ['C5','C7']],
  U: [...PYR, ['C4','O4']],
};
const HBONDS = { 'A-T': [['N6','O4'],['N1','N3']], 'A-U': [['N6','O4'],['N1','N3']], 'G-C': [['O6','N4'],['N1','N3'],['N2','O2']] };
const CODE = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG';
const AA3 = { F:'Phe',L:'Leu',S:'Ser',Y:'Tyr',C:'Cys',W:'Trp',P:'Pro',H:'His',Q:'Gln',R:'Arg',I:'Ile',M:'Met',T:'Thr',N:'Asn',K:'Lys',V:'Val',A:'Ala',D:'Asp',E:'Glu',G:'Gly','*':'Stop' };
const PRESETS = {
  gene: 'CGTAGAATTCATGGGTGAAAATGAAACTATTTGTTCTTAAGC',
  dick: 'CGCGAATTCGCG',
  // the DNA in the Cas9 R-loop structure 5F9R: 20-letter protospacer + TGG PAM + flank
  cas9: 'GGCGCATAAAGATGAGACGCTGGCGATTAG',
};
const CI = { T: 0, U: 0, C: 1, A: 2, G: 3 };
const aaOf = c => CODE[CI[c[0]] * 16 + CI[c[1]] * 4 + CI[c[2]]];
const AA_FULL = { A:'alanine', R:'arginine', N:'asparagine', D:'aspartic acid', C:'cysteine', E:'glutamic acid', Q:'glutamine', G:'glycine', H:'histidine', I:'isoleucine',
  L:'leucine', K:'lysine', M:'methionine', F:'phenylalanine', P:'proline', S:'serine', T:'threonine', W:'tryptophan', Y:'tyrosine', V:'valine' };
// HBB (beta-globin) coding sequence, letters 1-36 and 1-60 (NCBI NM_000518). HbS = c.20A>T, HbC = c.19G>A.
const HBB_A = 'ATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTT';
const HBB = { A: HBB_A, S: HBB_A.slice(0, 19) + 'T' + HBB_A.slice(20), C: HBB_A.slice(0, 18) + 'A' + HBB_A.slice(19),
  long: 'ATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAAC' };
const ALLELES = { A: { name: 'HbA', long: 'Typical allele' }, S: { name: 'HbS', long: 'Sickle cell allele' },
  C: { name: 'HbC', long: 'Hemoglobin C allele' }, M: { name: 'Yours', long: 'Your mutated allele' },
  LC: { name: 'C at −13,910', long: 'Most common version of the lactase switch' }, LT: { name: 'T at −13,910', long: 'Lactase persistence version of the switch' } };
const reduceMotion = window.matchMedia && window.matchMedia('(prefers-reduced-motion: reduce)').matches;
// Quality tiers. Pixel ratio is the cheapest real lever: 2.0 -> 1.0 quarters the fill rate,
// and a flat-shaded molecular scene has little fine detail to lose.
const QUAL = {
  full:     { label: 'Full',     px: 2,   lo: [12, 9], hi: [16, 12], c9: [10, 7], c9step: 1, spin: true,  crowd: 'live' },
  standard: { label: 'Standard', px: 1.5, lo: [10, 7], hi: [12, 9],  c9: [8, 6],  c9step: 1, spin: true,  crowd: 'live' },
  light:    { label: 'Light',    px: 1,   lo: [7, 5],  hi: [8, 6],   c9: [6, 4],  c9step: 2, spin: false, crowd: 'reduced' },
};
const QORDER = ['full', 'standard', 'light'];
// First guess from what the browser will tell us; the real decision is measured below.
function guessTier() {
  const cores = navigator.hardwareConcurrency || 4;
  const mem = navigator.deviceMemory || 4;
  if (cores <= 4 || mem <= 4) return 'standard';
  return 'full';
}

