const c=raw.d6,L=c.split('\n');
const info=L.filter(x=>/BUB1|O43683|inhib|BAY|checkpoint/.test(x)).slice(0,120);
const nonpoly=L.filter(x=>/ non-polymer /.test(x)).slice(0,60);
const headers=L.filter(x=>/^_(struct|exptl|refine|cell|symmetry)\./.test(x));
const entStart=L.findIndex(x=>x==='_entity.pdbx_fragment ');
const seq=L.filter(x=>/^ATOM /.test(x)).length, het=L.filter(x=>/^HETATM /.test(x)).length;
const compBlock=[];for(let i=0;i<L.length;i++)if(L[i]==='_chem_comp.formula_weight ')compBlock.push(...L.slice(i,i+22));
JSON.stringify({info,nonpoly,headers,entity_block:L.slice(Math.max(0,entStart-15),entStart+18),atom_rows:seq,hetatm_rows:het,chem_comp_block:compBlock},null,2)