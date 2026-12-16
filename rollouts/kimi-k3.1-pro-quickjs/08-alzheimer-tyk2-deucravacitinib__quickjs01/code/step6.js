const cif=raw.d1,sdf=raw.d4,seq=raw.d5.split("\n").slice(1).join("");
const ls=cif.split(/\r?\n/);
function block(prefix){const a=[];let on=false;for(const l of ls){if(l.startsWith(prefix)){on=true;a.push(l)}else if(on&&l.startsWith("#"))break;}return a;}
const formula=block("_pdbx_entity_nonpoly.").concat(block("_chem_comp."));
const ent=block("_entity_poly.").slice(0,35);
const details={seqLen:seq.length,fasta:raw.d5.split("\n")[0],cifFormula:formula.slice(0,40),entity:ent};
const val=sdf.split(/\r?\n/);const n=+val[3].slice(0,3),nb=+val[3].slice(3,6);const atoms=val.slice(4,4+n);const bonds=val.slice(4+n,4+n+nb);
const elems={};for(const a of atoms){const e=a.slice(31,34).trim();elems[e]=(elems[e]||0)+1}
const props={};let key=null;for(const l of val.slice(4+n+nb)){let m=l.match(/^> <([^>]+)>/);if(m){key=m[1];props[key]=""}else if(key&&l.trim()){props[key]+=l.trim();key=null}}
details.sdf={atoms:n,bonds:nb,elements:elems,properties:props};
const ai=ls.findIndex(x=>x.trim()==="_atom_site.group_PDB");let heads=[];for(let i=ai;i<ls.length&&ls[i].startsWith("_atom_site.");i++)heads.push(ls[i].trim());
const idx={};heads.forEach((h,i)=>idx[h.replace("_atom_site.","")]=i);const ar=[];for(let i=ai+heads.length;i<ls.length;i++){if(!/^(ATOM|HETATM) /.test(ls[i]))break;const p=ls[i].split(/\s+/),o={};heads.forEach((h,j)=>o[h.replace("_atom_site.","")]=p[j]);ar.push(o)}
const poly=ar.filter(a=>a.group_PDB==="ATOM");details.polymer={authSeqMin:Math.min(...poly.map(a=>+a.auth_seq_id)),authSeqMax:Math.max(...poly.map(a=>+a.auth_seq_id)),authChains:[...new Set(poly.map(a=>a.auth_asym_id))],labelAsym:[...new Set(poly.map(a=>a.label_asym_id))]};
const lig=ar.filter(a=>a.label_comp_id==="LB7");details.ligandExample=lig.slice(0,5).map(a=>({atom:a.label_atom_id,type:a.type_symbol,comp:a.label_comp_id,chain:a.auth_asym_id}));details.ligandAtoms=lig.length;details.ligandHeavyAtoms=lig.filter(a=>a.type_symbol!=="H").length;
const nums=ar.filter(a=>a.label_comp_id==="LB7"&&a.type_symbol!=="H").map(a=>a.Cartn_x&&({x:+a.Cartn_x,y:+a.Cartn_y,z:+a.Cartn_z,e:a.type_symbol})); const ef={};nums.forEach(a=>ef[a.e]=(ef[a.e]||0)+1);details.cifLigHeavyElements=ef;
details.jh2SeqMatch=seq.includes("MAFLHLCHLALRHGIP")?"N-terminal construct flanking sequence only":"";
details;