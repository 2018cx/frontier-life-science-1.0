function cifTable(txt,prefix){
 const L=txt.split('\n'); let start=L.findIndex(x=>x.startsWith(prefix+'.'));
 if(start<0)return [];
 while(start>0&&L[start-1].trim()!=='loop_')start--;
 if(L[start-1].trim()!=='loop_')return [];
 const keys=[]; let i=start;
 while(i<L.length&&L[i].startsWith('_')){keys.push(L[i++]);}
 const rows=[];
 while(i<L.length&&L[i].trim()&&!L[i].startsWith('_')&&!L[i].startsWith('#')&&L[i].trim()!=='loop_'){rows.push(L[i++]);}
 return {keys,rows};
}
function meta(txt){
 const L=txt.split('\n'), get=(p)=>L.filter(x=>x.startsWith(p));
 let title='';const i=L.findIndex(x=>x.startsWith('_struct.title'));
 if(i>=0)title=[L[i],L[i+1]||'',L[i+2]||''].join(' ');
 const tables={entity:cifTable(txt,'_entity'),nonpoly:cifTable(txt,'_pdbx_entity_nonpoly'),chem:cifTable(txt,'_chem_comp')};
 for(const k of Object.keys(tables)){tables[k].rows=tables[k].rows.filter(x=>!/^([ACGNT] |ALA |ARG |ASN |ASP |CYS |GLN |GLU |GLY |HIS |ILE |LEU |LYS |MET |PHE |PRO |SER |THR |TRP |TYR |VAL )/.test(x));}
 return {id:txt.slice(0,30),title,method:get('_exptl.method'),resolution:get('_refine.ls_d_res_high'),citation:(()=>{let j=L.findIndex(x=>x.startsWith('_citation.title'));return j<0?[]:L.slice(j,j+6)})(),tables};
}
function sdfInfo(s){
 const L=s.split('\n'), n=+L[3].slice(0,3), atoms=L.slice(4,4+n).map(x=>({x:+x.slice(0,10),y:+x.slice(10,20),z:+x.slice(20,30),el:x.slice(31,34).trim()}));
 const formula={};atoms.forEach(a=>formula[a.el]=(formula[a.el]||0)+1);
 return {header:L.slice(0,4),n_atoms:n,n_bonds:+L[3].slice(3,6),formula,atom_elements:atoms.map(a=>a.el).join(' '),tail:L.slice(4+n).filter(x=>x.startsWith('> <')).map(x=>x.replace(/^> <|>$/g,''))};
}
({pemrametostat_SDF:sdfInfo(raw.d2),structure_4X61:meta(raw.d7),structure_6V0P:meta(raw.d5)});