const fasta = raw.d2;
const cif = raw.d3;
const seq = fasta.split(/\r?\n/).filter(x=>!x.startsWith(">")).join("").trim();
const one = i => ({position:i, residue:seq[i-1], window:seq.slice(Math.max(0,i-6),i+5)});
const lines = cif.split(/\r?\n/);
const metadata = lines.filter(x=>/^(_struct\.title|_entity\.|_entity_src_gen\.|_exptl\.method|_refine\.ls_d_res_high|_citation\.title|_pdbx_database_status\.)/.test(x)).slice(0,100);
const ai = lines.findIndex(x=>x==="_atom_site.group_PDB");
let headers=[], atomRows=[];
if(ai>=0){
  let j=ai;
  while(lines[j] && lines[j].startsWith("_atom_site.")){headers.push(lines[j]);j++;}
  for(;j<lines.length && lines[j] && !lines[j].startsWith("#");j++) if(/^ATOM |^HETATM /.test(lines[j])) atomRows.push(lines[j].trim().split(/\s+/));
}
const h = Object.fromEntries(headers.map((x,i)=>[x.slice(11),i]));
const standard = new Set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL MSE".split(" "));
const groups={};
for(const r of atomRows){
  const key=[r[h.group_PDB]||r[h.group_PDB]===0?r[h.group_PDB]:r[0],r[h.label_comp_id],r[h.auth_asym_id],r[h.label_seq_id],r[h.auth_seq_id]].join("|");
  groups[key]=(groups[key]||0)+1;
}
const nonpoly={};
for(const r of atomRows){
  if(r[0]==="HETATM"){
    const k=[r[h.label_comp_id],r[h.auth_asym_id],r[h.label_seq_id],r[h.auth_seq_id]].join("|");
    nonpoly[k]=(nonpoly[k]||0)+1;
  }
}
const xyz = r=>[+r[h.Cartn_x],+r[h.Cartn_y],+r[h.Cartn_z]];
const dist=(a,b)=>Math.hypot(a[0]-b[0],a[1]-b[1],a[2]-b[2]);
const ligands={};
for(const r of atomRows){
  if(r[0]==="HETATM" && !["HOH"].includes(r[h.label_comp_id])){
    const k=[r[h.label_comp_id],r[h.auth_asym_id],r[h.label_seq_id]].join("|");
    (ligands[k]??=[]).push({r,p:xyz(r),element:r[h.type_symbol]});
  }
}
const protein=[];
for(const r of atomRows){
  if(r[0]==="ATOM" && standard.has(r[h.label_comp_id]) && r[h.type_symbol]!=="H") protein.push({r,p:xyz(r)});
}
const ligandReport=Object.entries(ligands).map(([k,atoms])=>{
  const lig=atoms.filter(a=>a.element!=="H");
  const contacts={};
  for(const a of lig){
    for(const p of protein){
      const d=dist(a.p,p.p);
      if(d<=5){
        const reskey=[p.r[h.label_comp_id],p.r[h.auth_asym_id],p.r[h.auth_seq_id]].join(":");
        contacts[reskey]=Math.min(contacts[reskey]??Infinity,d);
      }
    }
  }
  return {ligand:k,heavy_atom_count:lig.length,closest_residues_within_5A:Object.entries(contacts).map(([residue,min_distance_A])=>({residue,min_distance_A:+min_distance_A.toFixed(2)})).sort((a,b)=>a.min_distance_A-b.min_distance_A).slice(0,30)};
});
const f312=protein.filter(p=>p.r[h.auth_seq_id]==="312");
const f312Contacts=Object.entries(ligands).map(([k,atoms])=>{
  let min=Infinity;
  for(const a of atoms.filter(a=>a.element!=="H")) for(const p of f312) min=Math.min(min,dist(a.p,p.p));
  return {ligand:k,WT_F312_atoms:f312.length,minimum_distance_A:Number.isFinite(min)?+min.toFixed(2):null};
});
({sequence_length:seq.length, positions:[one(312),one(508)], metadata, atom_site_headers:headers, heteroatom_groups:nonpoly, ligand_contact_analysis:ligandReport, WT_F312_to_ligands:f312Contacts});