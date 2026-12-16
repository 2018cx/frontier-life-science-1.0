const L=raw.d2.split('\n');
function block(tag){const i=L.findIndex(x=>x===tag);if(i<0)return[];let j=i+1;while(j<L.length&&!L[j].startsWith('#'))j++;return L.slice(i,j).filter(x=>x&&!x.startsWith('#')&&!x.startsWith('_'))}
const atomHead=L.findIndex(x=>x==='_atom_site.group_PDB');let ah=[];for(let i=atomHead;i<L.length&&L[i].startsWith('_atom_site.');i++)ah.push(L[i]);
const ix=Object.fromEntries(ah.map((x,i)=>[x.slice(11),i]));
const atoms=L.filter(x=>/^(ATOM|HETATM) /.test(x)).map(x=>{const a=x.trim().split(/\s+/);return Object.fromEntries(Object.entries(ix).map(([k,i])=>[k,a[i]]))});
const lig=atoms.filter(a=>a.group_PDB==='HETATM'&&!['HOH','SO4','PO4','GOL','EDO','DMS','CL','NA','MG'].includes(a.label_comp_id));
const proteins=atoms.filter(a=>a.group_PDB==='ATOM'&&a.type_symbol!=='H');
const dist=(a,b)=>Math.hypot(+a.Cartn_x-+b.Cartn_x,+a.Cartn_y-+b.Cartn_y,+a.Cartn_z-+b.Cartn_z);
const ligIds=[...new Set(lig.map(a=>a.label_comp_id))];
const contacts={};for(const id of ligIds){const la=lig.filter(a=>a.label_comp_id===id);const m=new Map();for(const a of proteins)for(const b of la){const d=dist(a,b);if(d<=4){const key=a.label_comp_id+':'+a.auth_seq_id;const v=m.get(key);if(!v||d<v.d)m.set(key,{res:key,chain:a.auth_asym_id,d:+d.toFixed(2)})}}contacts[id]=[...m.values()].sort((a,b)=>a.d-b.d).slice(0,30)}
const cys=proteins.filter(a=>+a.auth_seq_id===797);let cystine=[];for(const a of cys)for(const b of lig){const d=dist(a,b);if(d<4)cystine.push({protein:a.label_atom_id,res:a.label_comp_id+':'+a.auth_seq_id,ligand:b.label_comp_id+':'+b.label_atom_id,d:+d.toFixed(3)})}
const structConn=L.filter(x=>/^(covale|metalc|disulf|hydrog|saltbr)/.test(x)).slice(0,40);
const descriptions=L.filter(x=>/(_entity\.pdbx_description|_entity\.pdbx_mutation|_chem_comp\.|_struct_conn_type\.id|_pdbx_entity_nonpoly)/.test(x));
JSON.stringify({n_atoms:atoms.length,ligandIDs:ligIds,ligandAtoms:ligIds.map(id=>[id,lig.filter(a=>a.label_comp_id===id).length]),contacts,cys797_contacts:cystine,structConn,descriptions:descriptions.slice(0,100)},null,2);