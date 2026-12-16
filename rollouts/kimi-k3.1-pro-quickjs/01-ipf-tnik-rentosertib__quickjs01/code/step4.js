const lines = raw.d2.split('\n');
const seqBlock = (key) => { const i=lines.findIndex(l=>l.startsWith(key)); return i<0?'':lines.slice(i,i+8).join('\n'); };
const het = lines.filter(l=>/^(HETATM|ATOM  )/.test(l) && (/^HETATM/.test(l) || / (ATP|ADP) /.test(l)));
const lig = lines.filter(l=>l.startsWith('HETATM'));
const chems = lines.filter(l=>/^_chem_comp\./.test(l));
const compIds=[...new Set(lig.map(l=>l.slice(17,20).trim()))];
const atoms=lines.filter(l=>/^(ATOM  |HETATM)/.test(l)).map(l=>({a:l.slice(12,16).trim(),res:l.slice(17,20).trim(),chain:l[21],n:l.slice(22,26).trim(),x:+l.slice(30,38),y:+l.slice(38,46),z:+l.slice(46,54),e:l.slice(76,78).trim()}));
const contacts={};
for(const id of compIds){const la=atoms.filter(a=>a.res===id); contacts[id]=atoms.filter(a=>a.res!==id && la.some(b=>(a.x-b.x)**2+(a.y-b.y)**2+(a.z-b.z)**2<16)).map(a=>`${a.chain}:${a.res}${a.n}:${a.a}`);}
const sdf=raw.d1.split('\n'), na=+sdf[3].slice(0,3), nb=+sdf[3].slice(3,6);
const elems={}; for(let i=4;i<4+na;i++){const e=sdf[i].slice(31,34).trim(); elems[e]=(elems[e]||0)+1;}
({entity:seqBlock('_entity_poly.pdbx_seq_one_letter_code'), het, compIds, chem_comps:chems, contacts, drug_atom_count:na, drug_bond_count:nb, drug_elements:elems, drug_first_atoms:sdf.slice(4,12)})