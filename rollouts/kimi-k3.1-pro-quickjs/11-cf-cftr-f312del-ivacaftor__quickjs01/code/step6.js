const pdb=raw.d5, cif=raw.d3, seq=raw.d2.split(/\r?\n/).filter(x=>!x.startsWith(">")).join("").trim();
const lines=pdb.split(/\r?\n/);
const atoms=lines.filter(x=>/^(ATOM  |HETATM)/.test(x)).map((x,i)=>({line:x,record:x.slice(0,6).trim(),serial:x.slice(6,11).trim(),name:x.slice(12,16).trim(),alt:x[16],comp:x.slice(17,20).trim(),chain:x[21],seq:+x.slice(22,26),icode:x[26],x:+x.slice(30,38),y:+x.slice(38,46),z:+x.slice(46,54),element:x.slice(76,78).trim()}));
const groups={};
for(const a of atoms){const k=[a.record,a.comp,a.chain,a.seq,a.icode].join(":"); groups[k]=(groups[k]||0)+1;}
const protein=atoms.filter(a=>a.record==="ATOM"&&a.element!=="H");
const ligands={};
for(const a of atoms.filter(a=>a.record==="HETATM"&&!["HOH"].includes(a.comp)&&a.element!=="H")){
  const k=[a.comp,a.chain,a.seq,a.icode].join(":");(ligands[k]??=[]).push(a);
}
const dist=(a,b)=>Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z);
const contactFor=(a,site)=>{let min=Infinity; for(const b of site) min=Math.min(min,dist(a,b));return min;};
const ligandReport=Object.entries(ligands).map(([k,ls])=>{
  const contacts={};
  for(const a of ls)for(const b of protein){const d=dist(a,b);if(d<=5){const key=[b.comp,b.chain,b.seq,b.icode].join(":");contacts[key]=Math.min(contacts[key]??Infinity,d);}}
  return {ligand:k,n_atoms:ls.length,closest_contacts:Object.entries(contacts).map(([residue,d])=>({residue,d:+d.toFixed(2)})).sort((a,b)=>a.d-b.d).slice(0,35)};
});
const f=protein.filter(a=>a.seq===312);
const f312Contacts=Object.entries(ligands).map(([k,ls])=>({ligand:k,min_dist_to_F312:+Math.min(...ls.map(a=>contactFor(a,f))).toFixed(2)}));
const compseq={};
for(const a of protein){const k=a.chain;(compseq[k]??={})[a.seq]=a.comp;}
const chains=Object.fromEntries(Object.entries(compseq).map(([k,v])=>{const nums=Object.keys(v).map(Number).sort((a,b)=>a-b);return [k,{chain:k,n_residues:nums.length,min:nums[0],max:nums.at(-1),contains_auth312:312 in v,res312:v[312]}];}));
const hetMetadata=[];
const cl=cif.split(/\r?\n/);
for(let i=0;i<cl.length;i++) if(/^_(struct|exptl|entity|pdbx_entity_nonpoly|chem_comp|refine|em_3d_reconstruction|em_3d_fitting)\./.test(cl[i]) && cl[i].trim()) hetMetadata.push(cl[i]);
const titleLines=lines.filter(x=>/^(TITLE|COMPND|SOURCE|REMARK   2 RESOLUTION|HETNAM|FORMUL|SEQADV)/.test(x)).slice(0,180);
({PDB_atom_lines:atoms.length,chains,atom_groups:groups,F312_atoms:f.map(a=>({chain:a.chain,comp:a.comp,seq:a.seq,name:a.name})),ligand_contact_analysis:ligandReport,F312_ligand_contacts:f312Contacts,record_metadata:titleLines,cif_metadata:hetMetadata.slice(0,160)});