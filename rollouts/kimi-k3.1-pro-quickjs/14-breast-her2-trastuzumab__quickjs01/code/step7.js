const fasta=raw.d1,seq=fasta.split('\n').filter(x=>!x.startsWith('>')).join('').trim(),L=raw.d1?null:null;
const three={ALA:'A',ARG:'R',ASN:'N',ASP:'D',CYS:'C',GLN:'Q',GLU:'E',GLY:'G',HIS:'H',ILE:'I',LEU:'L',LYS:'K',MET:'M',PHE:'F',PRO:'P',SER:'S',THR:'T',TRP:'W',TYR:'Y',VAL:'V'};
const pdb3=raw.d1?null:null;
// raw.d1 is the UniProt FASTA; raw.d6 is not used. The structure text is no longer addressable under another ID.
// Re-derive basic human ERBB2 sequence facts available in this fetch.
const ecd=seq.slice(22,652),ecto=seq.slice(22,652),cyto=seq.slice(675);
const contactRes=[557,558,560,561,569,570,571,572,573,579,591,593,596,598,600,602,603,604,605];
const mapOffset=22;
({accession:fasta.match(/sp\|([^|]+)/)[1],sequenceLength:seq.length,N_terminal_23:seq.slice(0,23),extracellular_candidate_len:ecto.length,HER2_signal_peptide_len:22,HER2_PDB_domain_IV_contacts_if_PDB_numbering_offset_22:contactRes.map(i=>({PDB:i,UniProt:i+mapOffset,aa:seq[i+mapOffset-1]})),C_terminal_length:cyto.length,sequence_SHA_like_simple_hash:[...seq].reduce((h,c)=>((h*31+c.charCodeAt(0))>>>0),0)})