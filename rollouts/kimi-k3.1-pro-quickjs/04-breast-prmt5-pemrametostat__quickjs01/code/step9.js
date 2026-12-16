function rows(txt,head){
 const L=txt.split('\n'),i=L.findIndex(x=>x.trim()===head);
 if(i<0)return {fields:[],rows:[]};
 const fields=[];let j=i+1;
 while(j<L.length&&L[j].startsWith('_'))fields.push(L[j++].trim());
 const rr=[];
 while(j<L.length&&L[j].trim()&&L[j].trim()[0]!=='#'&&L[j].trim()!=='loop_'){rr.push(L[j].trim().split(/\s+/));j++;}
 return {fields,rows:rr};
}
const at=rows(raw.d7,'_atom_site.group_PDB');
const ix=Object.fromEntries(at.fields.map((x,i)=>[x,i]));
const atoms=at.rows.filter(r=>r.length>=at.fields.length).map(r=>({group:r[ix['_atom_site.group_PDB']],atom:r[ix['_atom_site.label_atom_id']],comp:r[ix['_atom_site.label_comp_id']],chain:r[ix['_atom_site.auth_asym_id']],seq:r[ix['_atom_site.auth_seq_id']],x:+r[ix['_atom_site.Cartn_x']],y:+r[ix['_atom_site.Cartn_y']],z:+r[ix['_atom_site.Cartn_z']],element:r[ix['_atom_site.type_symbol']]}));
const proteins=atoms.filter(a=>a.group==='ATOM');
const chains={};proteins.forEach(a=>{chains[a.chain]??={res:new Set(),atoms:0,min:Infinity,max:-Infinity};chains[a.chain].res.add(a.comp+':'+a.seq);chains[a.chain].atoms++;if(Number.isFinite(+a.seq)){chains[a.chain].min=Math.min(chains[a.chain].min,+a.seq);chains[a.chain].max=Math.max(chains[a.chain].max,+a.seq)}});
const dist=(a,b)=>Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z);
function analyzeLigand(comp,controlled=false){
 const lig=atoms.filter(a=>a.group==='HETATM'&&a.comp===comp&&a.element!=='H');
 const near={};
 for(const l of lig)for(const p of proteins){const d=dist(l,p);if(d<=5){const k=p.chain+' '+p.comp+p.seq;near[k]=Math.min(near[k]??99,d)}}
 const contacts=Object.entries(near).sort((a,b)=>a[1]-b[1]);
 const prmt5=proteins.filter(p=>p.chain===contacts.map(x=>x[0].split(' ')[0]).sort((a,b)=>contacts.reduce((s,x)=>s+(x[0].startsWith(a+' ')?1:0),0)-contacts.reduce((s,x)=>s+(x[0].startsWith(b+' ')?1:0),0))[0]);
 const within=proteins.filter(p=>lig.some(l=>dist(l,p)<=5));
 const beyond=proteins.filter(p=>!within.includes(p));
 return {n_heavy_atoms:lig.length,centroid:[1,2,3].map(()=>0).map((_,k)=>['x','y','z'][k]).map(k=>lig.reduce((s,a)=>s+a[k],0)/lig.length),
 contacts_within_5A:contacts,contact_atoms:within.length,n_contact_residues:Object.keys(near).length,
 min_protein_distance:Math.min(...lig.flatMap(l=>proteins.map(p=>dist(l,p)))),
 nearest_median_control:Amedian(beyond.map(p=>Math.min(...lig.map(l=>dist(l,p)))))};
}
function Amedian(x){x=x.filter(Number.isFinite).sort((a,b)=>a-b);return x.length?x[Math.floor(x.length/2)]:null}
const ss=raw.d2.split('\n'),n=+ss[3].slice(0,3),props={};
for(let i=4+n;i<ss.length;i++)if(ss[i].startsWith('> <'))props[ss[i].replace(/^> <|>$/g,'')]=ss[i+1]||'';
const ligandInfo={chain_summaries:Object.fromEntries(Object.entries(chains).map(([k,v])=>[k,{n_atoms:v.atoms,n_residues:v.res.size,auth_seq_min:v.min,auth_seq_max:v.max}])),EPZ015666_3XV:analyzeLigand('3XV'),SAM:analyzeLigand('SAM'),pemrametostat_identity:{CID:props.PUBCHEM_COMPOUND_CID,formula:props.PUBCHEM_MOLECULAR_FORMULA,IUPAC:props.PUBCHEM_IUPAC_NAME,SMILES:props.PUBCHEM_SMILES,InChIKey:props.PUBCHEM_INCHIKEY,mass:props.PUBCHEM_EXACT_MASS,charge:props.PUBCHEM_TOTAL_CHARGE,rotatable:props.PUBCHEM_CACTVS_ROTATABLE_BOND,HBD:props.PUBCHEM_CACTVS_HBOND_DONOR,HBA:props.PUBCHEM_CACTVS_HBOND_ACCEPTOR}};
ligandInfo;