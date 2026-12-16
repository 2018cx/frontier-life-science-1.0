const s=raw.d2, L=s.split('\n');
const out=[];
for(const tag of ['_struct.title','_entity.id ','_chem_comp.id ','_pdbx_entity_nonpoly.entity_id','_citation.title','_struct_keywords.pdbx_keywords']){
 const i=L.findIndex(x=>x===tag.trim()); out.push('\n### '+tag+' @'+i+'\n'+L.slice(Math.max(0,i),i+45).join('\n'));
}
out.push('\n### exact ligand-related lines\n'+L.filter(x=>/(nifedipine|dihydropyridine|DHP|NIF|amlodipine)/i.test(x)).join('\n'));
out.join('\n');