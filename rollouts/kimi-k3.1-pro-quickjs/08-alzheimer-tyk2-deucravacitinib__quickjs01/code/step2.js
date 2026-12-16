const s=raw.d1;
function grab(re){const m=s.match(re);return m?m[0]:"";}
const lines=s.split(/\r?\n/);
const out={};
for(const k of ["_struct.title","_exptl.method","_refine.ls_d_res_high","_citation.title","_citation.journal_abbrev","_citation.year"]){
 const i=lines.findIndex(x=>x.startsWith(k)); if(i>=0) out[k]=lines.slice(i,i+3).join(" ").slice(0,500);
}
out.chemComp=lines.filter(x=>/^_chem_comp\.(id|name|type)/.test(x)||/^BMS /.test(x)).slice(0,30);
let ai=lines.findIndex(x=>x.trim()==="_atom_site.group_PDB");
let ah=[],al=[];
for(let i=ai;i<lines.length;i++){
 if(lines[i].startsWith("_atom_site.")) {ah.push(lines[i].trim());continue;}
 if(ah.length && /^(ATOM|HETATM) /.test(lines[i])) {al.push(lines[i]);continue;}
 if(ah.length && al.length) break;
}
const names=ah.map(x=>x.replace("_atom_site.",""));
const atoms=al.map(l=>{const p=l.split(/\s+/),o={};names.forEach((n,i)=>o[n]=p[i]);return o;});
const aa=new Set(["ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL"]);
const ligNames=[...new Set(atoms.filter(a=>a.group_PDB==="HETATM"&&!aa.has(a.label_comp_id)&&a.label_comp_id!=="HOV"&&a.label_comp_id!=="HOH").map(a=>a.label_comp_id))];
out.atomRows=atoms.length;out.ligands=ligNames;out.chains=[...new Set(atoms.map(a=>a.label_asym_id))];
const lig=atoms.filter(a=>ligNames.includes(a.label_comp_id)&&a.type_symbol!=="H");
const prot=atoms.filter(a=>a.group_PDB==="ATOM"&&a.type_symbol!=="H");
out.ligandAtoms=lig.length;
out.bindingSite={};
for(const L of ligNames){
 const la=lig.filter(a=>a.label_comp_id===L);
 const rs=new Map();
 for(const a of la)for(const p of prot){const d=Math.hypot(+a.Cartn_x-+p.Cartn_x,+a.Cartn_y-+p.Cartn_y,+a.Cartn_z-+p.Cartn_z);if(d<=4.5){const k=p.label_asym_id+":"+p.label_comp_id+":"+p.label_seq_id; const v=rs.get(k)||{min:99,n:0};v.min=Math.min(v.min,d);v.n++;rs.set(k,v)}}
 out.bindingSite[L]=[...rs].map(([k,v])=>({res:k,min:+v.min.toFixed(2),contacts:v.n})).sort((a,b)=>a.min-b.min).slice(0,30);
}
out.titleLines=lines.slice(0,120).filter(x=>/^(_struct|_exptl|_cell|_symmetry|_entity|_struct_keywords|_citation)/.test(x)).slice(0,40);
out;