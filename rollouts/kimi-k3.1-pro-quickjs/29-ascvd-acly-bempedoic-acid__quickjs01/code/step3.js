const t=raw.d1, L=t.split('\n');
function around(p,n=20){let i=L.findIndex(x=>x.includes(p));return i<0?'not found':L.slice(Math.max(0,i-3),i+n).join('\n')}
['# \n_struct.title','_struct.title','_citation.title','_chem_comp.id CIT','_chem_comp.id BEM','_entity.pdbx_description','ADP','COA'];
JSON.stringify({struct:around('_struct.title',8),citation:around('_citation.title',8),entities:around('_entity.pdbx_description',35),nonpoly:around('_pdbx_entity_nonpoly.entity_id',35),chem:around('_chem_comp.id',80)},null,2)