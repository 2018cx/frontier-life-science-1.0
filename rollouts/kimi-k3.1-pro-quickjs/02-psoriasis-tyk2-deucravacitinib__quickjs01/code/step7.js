const pl=raw.d1.split(/\n/);
const first=pl.find(x=>x.startsWith('HETATM'));
function atom(l){return {serial:+l.slice(6,11),name:l.slice(12,16).trim(),res:l.slice(17,20).trim(),chain:l.slice(21,22),num:+l.slice(22,26),el:l.slice(76,78).trim(),x:+l.slice(30,38),y:+l.slice(38,46),z:+l.slice(46,54),b:+l.slice(60,66),occ:+l.slice(54,60)}}
const atoms=pl.filter(x=>/^(ATOM  |HETATM)/.test(x)).map(atom);
const lig=atoms.filter(a=>a.res==='LB7'&&a.chain==='A'&&a.el!=='H');
const pro=atoms.filter(a=>a.res!=='LB7'&&a.res!=='HOH'&&a.res!=='CL'&&a.el!=='H'&&a.chain==='A');
const contacts={};
for(const a of pro){let dmin=1e9,near='';for(const b of lig){const d=Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z);if(d<dmin){dmin=d;near=b.name}}if(dmin<=4.5){const k=a.res+a.num;contacts[k]=Math.min(dmin,contacts[k]||99)}}
const sdf=raw.d2.split(/\n/), elems={};
for(const l of sdf.slice(4,4+53)){const e=l.slice(31,34).trim();elems[e]=(elems[e]||0)+1}
const ligEl={};for(const a of atoms.filter(a=>a.res==='LB7'&&a.chain==='A'))ligEl[a.el]=(ligEl[a.el]||0)+1;
let props={},cur='';for(const l of sdf){if(l.startsWith('> <'))cur=l.replace(/[> <>]/g,'');else if(cur&&l.trim()){props[cur]=l.trim();cur=''}}
const polar=[];for(const a of pro.filter(a=>['N','O'].includes(a.el))){for(const b of lig.filter(a=>['N','O'].includes(a.el))){const d=Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z);if(d<=3.5)polar.push({protein:a.res+a.num+':'+a.name,ligand:b.name,d:+d.toFixed(2)})}}
({firstHETATM:first,firstParsed:atom(first),ligandChainA:{heavyAtoms:lig.length,elements:ligEl,occRange:[Math.min(...lig.map(a=>a.occ)),Math.max(...lig.map(a=>a.occ))],Bmean:lig.reduce((s,a)=>s+a.b,0)/lig.length},pubchem:{CID:props.PUBCHEM_COMPOUND_CID,formula:props.PUBCHEM_MOLECULAR_FORMULA,InChIKey:props.PUBCHEM_INCHIKEY,SMILES:props.PUBCHEM_SMILES,elements:elems},contactsWithin4_5A:Object.entries(contacts).sort((a,b)=>a[1]-b[1]),polarContactsLe3_5A:polar.sort((a,b)=>a.d-b.d)});