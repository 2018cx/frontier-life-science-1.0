const s=raw.d1;
const out={bytes:s.length};
for(const k of ['_struct.title','_entity.pdbx_description','_entity_poly.pdbx_seq_one_letter_code','_exptl.method','_refine.ls_d_res_high','_citation.title']) {
  const i=s.indexOf('\n'+k+' ');
  if(i>=0) out[k]=s.slice(i+1,s.indexOf('\n',i+1)).trim();
}
const atoms=s.split('\n').filter(x=>/^(ATOM|HETATM) /.test(x));
out.atom_lines=atoms.length;
out.first_atoms=atoms.slice(0,3);
out.last_atoms=atoms.slice(-3);
const chainCounts={};
for(const a of atoms){const p=a.trim().split(/\s+/); const key=p[6]+'/'+p[8]; chainCounts[key]=(chainCounts[key]||0)+1;}
out.chain_counts=chainCounts;
out.entity_text=s.split('\n').filter(x=>/dupi|Dupi|interleukin|Interleukin|receptor|Receptor|antibody|Antibody|immunoglobulin/.test(x)).slice(0,80);
out;