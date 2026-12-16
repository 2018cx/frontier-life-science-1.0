const L=raw.d2.split('\n');
const sections=['_struct.title','_entity.id','_chem_comp.id','_pdbx_entity_nonpoly.entity_id','_struct_keywords.pdbx_keywords','_citation.title'];
let out=[];
for(const t of sections){const i=L.findIndex(x=>x.trim()===t);out.push('## '+t+' line '+i+'\n'+L.slice(i,i+30).join('\n'));}
const ai=L.findIndex(x=>x.trim()==='_atom_site.group_PDB');
out.push('## atom header\n'+L.slice(ai,ai+28).join('\n'));
out.push('## ligand-related\n'+L.filter(x=>/(nifedipine|dihydropyridine|\bNIF\b|\bDHP\b|\b8A1\b)/i.test(x)).slice(0,80).join('\n'));
out.join('\n');