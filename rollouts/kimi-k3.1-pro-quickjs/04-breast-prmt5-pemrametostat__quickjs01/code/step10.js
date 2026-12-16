const L=raw.d7.split('\n');
const start=L.findIndex(x=>x.trim()==='_atom_site.group_PDB');
const fieldLines=L.slice(start,start+30);
const firstAtoms=L.filter(x=>/^(ATOM|HETATM) /.test(x)).slice(0,4);
const start6=raw.d5.split('\n').findIndex(x=>x.trim()==='_atom_site.group_PDB');
({fields4X61:fieldLines,first_atoms_4X61:firstAtoms,fields6V0P:raw.d5.split('\n').slice(start6,start6+25),sample6V0P:raw.d5.split('\n').filter(x=>/^(ATOM|HETATM) /.test(x)).slice(0,2),sequence_4X61:(()=>{let a=raw.d7.split('\n'),i=a.findIndex(x=>x.startsWith('_entity_poly.pdbx_seq_one_letter_code_can'));return a.slice(i,i+14).join('\n')})()});