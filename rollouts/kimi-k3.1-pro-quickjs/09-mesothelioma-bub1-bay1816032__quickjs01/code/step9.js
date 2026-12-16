const c=raw.d6,L=c.split('\n'),u=raw.d2,s=raw.d1;
const hs=['group_PDB','id','type_symbol','label_atom_id','label_alt_id','label_comp_id','label_asym_id','label_entity_id','label_seq_id','pdbx_PDB_ins_code','Cartn_x','Cartn_y','Cartn_z','occupancy','B_iso_or_equiv','pdbx_formal_charge','auth_seq_id','auth_comp_id','auth_asym_id','auth_atom_id','pdbx_PDB_model_num'];
const hloc={};hs.forEach(h=>hloc[h]=L.indexOf('_atom_site.'+h));
const atoms=[];
for(const line of L){if(!/^(ATOM|HETATM) /.test(line))continue;const t=line.trim().split(/\s+/),a={};for(const h of hs){const i=hloc[h];a[h]=i<0?null:t[i- L.findIndex(x=>x.startsWith('_atom_site.'))];} // corrected below
 const start=L.findIndex(x=>x.startsWith('_atom_site.'));
 // Explicit token indexes in standard atom_site loop.
 a={group:t[0],id:t[1],el:t[2],atom:t[3].replaceAll("'",''),comp:t[5],chain:t[15],res:+t[14],x:+t[10],y:+t[11],z:+t[12],occ:+t[13]};atoms.push(a);
}
const prot=atoms.filter(a=>a.group==='ATOM'),adp=atoms.filter(a=>a.group==='HETATM'&&a.comp==='ADP');
const ligandByChain={};for(const a of adp)(ligandByChain[a.chain]??=[]).push(a);
const contacts={};for(const [chain,la] of Object.entries(ligandByChain)){const near={};let mind=1e9;for(const a of prot){for(const l of la){const d=Math.hypot(a.x-l.x,a.y-l.y,a.z-l.z);if(d<mind)mind=d;if(d<=5&&a.chain===chain){const k=a.comp+' '+a.res;if(!near[k]||near[k].d>d)near[k]={d:+d.toFixed(2),atom:a.atom};}}}contacts[chain]={ADP_atoms:la.length,ADP_center:la.reduce((o,a)=>({x:o.x+a.x/la.length,y:o.y+a.y/la.length,z:o.z+a.z/la.length}),{x:0,y:0,z:0}),minimum_protein_distance_A:+mind.toFixed(2),residues_within_5A:Object.entries(near).sort((a,b)=>a[1].d-b[1].d)};}
const ranges={};for(const a of prot){(ranges[a.chain]??=new Set()).add(a.res)}for(const k in ranges){const r=[...ranges[k]].sort((a,b)=>a-b);ranges[k]={count:r.length,min:r[0],max:r.at(-1)};}
const site=L.findIndex(x=>x==='_atom_site.group_PDB '), nonProteinComps=[...new Set(atoms.filter(a=>a.group==='HETATM').map(a=>a.comp))];
const seq=u.split('\n').slice(1).join('').replace(/\s/g,'');
// Recompute SDF formula and bond valence summary; no inferred assay result.
const sl=s.split('\n'),na=+sl[3].slice(0,3),nb=+sl[3].slice(3,6);const sa=sl.slice(4,4+na).map(x=>({x:+x.slice(0,10),y:+x.slice(10,20),z:+x.slice(20,30),el:x.slice(31,34).trim()}));
const fc={};for(const a of sa)fc[a.el]=(fc[a.el]||0)+1;const flat=sa.every(a=>a.z===0);
JSON.stringify({structure:{atom_records:atoms.length,protein_atom_records:prot.length,chains:ranges,ADP_contacts:contacts,hetero_components:nonProteinComps,BAY_name_or_CID_mentions:c.split('\n').filter(x=>/BAY|1816032|118958833|QVOGVAVHOLLLAZ/.test(x))},human_BUB1:{length:seq.length,residue_749:seq[748],residue_1085:seq[1084],construct749to1085_length:seq.slice(748).length,construct_start:seq.slice(748,778),construct_end:seq.slice(-30)},drug_SDF:{atom_count:na,bond_count:nb,element_counts:fc,all_z_zero:flat,property_names:s.split('\n').filter(x=>x.startsWith('> <')).map(x=>x.slice(3,-1))}},null,2)