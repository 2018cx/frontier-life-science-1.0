const pdb = raw.d8.split(/\r?\n/), sdf = raw.d9.split(/\r?\n/);
const atoms = pdb.filter(x=>/^(ATOM  |HETATM)/.test(x));
const het = {};
const hetAtoms = {};
for (const line of atoms.filter(x=>x.startsWith('HETATM'))) {
  const key = line.slice(17,20).trim(); het[key]=(het[key]||0)+1;
  const c=line.slice(21,22); hetAtoms[key+' chain '+c]=(hetAtoms[key+' chain '+c]||0)+1;
}
const chains={};
for(const line of atoms.filter(x=>x.startsWith('ATOM')&&x.slice(12,16).trim()==='CA')){
 const c=line.slice(21,22); chains[c]=(chains[c]||0)+1;
}
const res={};
for(const line of atoms.filter(x=>x.startsWith('ATOM'))){
 const c=line.slice(21,22), r=+line.slice(22,26);
 res[c]??=new Set();res[c].add(r);
}
const three={ALA:'A',ARG:'R',ASN:'N',ASP:'D',CYS:'C',GLN:'Q',GLU:'E',GLY:'G',HIS:'H',ILE:'I',LEU:'L',LYS:'K',MET:'M',PHE:'F',PRO:'P',SER:'S',THR:'T',TRP:'W',TYR:'Y',VAL:'V'};
let seqs={};
for(const c in res){seqs[c]=[...res[c]].sort((a,b)=>a-b).map(n=>{const l=atoms.find(x=>x.startsWith('ATOM')&&x.slice(21,22)===c&&+x.slice(22,26)===n);return three[l.slice(17,20).trim()]||'X'}).join('');}
const canonical=raw.d1.split(/\r?\n/).slice(1).join('').trim();
const canonicalCore=seqs.A?seqs.A.split('').filter(a=>canonical.includes(a)).length:0;
const title=pdb.filter(x=>x.startsWith('TITLE')||x.startsWith('COMPND')||x.startsWith('SOURCE')||x.startsWith('EXPDTA')||x.startsWith('REMARK   2')).slice(0,60).join('\n');
const formula={};for(const line of sdf.slice(4,4+63)){const e=line.slice(31,34).trim();formula[e]=(formula[e]||0)+1;}
const coords=sdf.slice(4,4+63).filter(l=>l.slice(31,34).trim()!=='H').map(l=>({e:l.slice(31,34).trim(),x:+l.slice(0,10),y:+l.slice(10,20),z:+l.slice(20,30)}));
const centroid=coords.reduce((p,a)=>({x:p.x+a.x/coords.length,y:p.y+a.y/coords.length,z:p.z+a.z/coords.length}),{x:0,y:0,z:0});
({title, atom_records:atoms.length,heterogens:het,heterogen_atoms:hetAtoms,CA_counts:chains,chain_ranges:Object.fromEntries(Object.entries(res).map(([c,s])=>[c,[Math.min(...s),Math.max(...s),s.size]])),chain_sequences:seqs,canonical_tau_length:canonical.length,sildenafil_present_in_pdb:/sildenafil|VGR/i.test(raw.d8),sdf_heavy_atom_formula:formula,sdf_heavy_atom_centroid:centroid,sdf_atoms:sdf[3]});