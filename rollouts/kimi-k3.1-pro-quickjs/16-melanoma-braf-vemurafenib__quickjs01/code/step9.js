(() => {
  const L=raw.d1.split(/\r?\n/), atoms=L.filter(x=>/^(ATOM|HETATM) /.test(x)).map(x=>x.trim().split(/\s+/));
  const aa3={ALA:'A',ARG:'R',ASN:'N',ASP:'D',CYS:'C',GLN:'Q',GLU:'E',GLY:'G',HIS:'H',ILE:'I',LEU:'L',LYS:'K',MET:'M',PHE:'F',PRO:'P',SER:'S',THR:'T',TRP:'W',TYR:'Y',VAL:'V'};
  const seq=raw.d2.split(/\r?\n/).slice(1).join('');
  const prot=atoms.filter(a=>a[0]==='ATOM'), lig=atoms.filter(a=>a[0]==='HETATM'&&a[5]==='032');
  const residues={}; for(const a of prot){const n=+a[16];(residues[n]??={name:a[17],atoms:0}).atoms++;}
  const positions=Object.keys(residues).map(Number).sort((a,b)=>a-b);
  const comparisons=positions.filter(n=>n>=1&&n<=seq.length&&residues[n].name in aa3).map(n=>({position:n,expected:seq[n-1],observed:aa3[residues[n].name],name:residues[n].name}));
  const mismatches=comparisons.filter(x=>x.expected!==x.observed);
  const dist=(a,b)=>Math.hypot(+a[10]-+b[10],+a[11]-+b[11],+a[12]-+b[12]);
  const allContacts=[];
  for(const p of prot)for(const d of lig){const dd=dist(p,d);if(dd<=4.5)allContacts.push({position:+p[16],residue:p[17],protein_atom:p[3],ligand_atom:d[3],ligand_element:d[2],distance:+dd.toFixed(3),protein_element:p[2]});}
  allContacts.sort((a,b)=>a.distance-b.distance);
  const near={}; for(const c of allContacts){const k=c.position+' '+c.residue;(near[k]??={minimum_A:99,n_atom_pairs:0});near[k].minimum_A=Math.min(near[k].minimum_A,c.distance);near[k].n_atom_pairs++;}
  const sl=raw.d6.split(/\r?\n/),na=+sl[3].slice(0,3),nb=+sl[3].slice(3,6);
  const satoms=[];for(let i=0;i<na;i++){const p=sl[4+i].trim().split(/\s+/);satoms.push({element:p[3],xyz:p.slice(0,3).map(Number)});}
  const sbonds=[];for(let i=0;i<nb;i++){const p=sl[4+na+i].trim().split(/\s+/).map(Number);sbonds.push({a:p[0],b:p[1],order:p[2]});}
  const sdfHeavy=satoms.filter(a=>a.element!=='H');
  const formula=x=>Object.fromEntries([...new Set(x.map(a=>a.element??a[2]))].sort().map(e=>[e,x.filter(a=>(a.element??a[2])===e).length]));
  const heavyDegree=satoms.map((a,i)=>({element:a.element,heavyNeighbors:0}));for(const b of sbonds){if(satoms[b.a-1].element!=='H'&&satoms[b.b-1].element!=='H'){heavyDegree[b.a-1].heavyNeighbors++;heavyDegree[b.b-1].heavyNeighbors++;}}
  const bondOrders={};for(const b of sbonds){const k=satoms[b.a-1].element+'-'+satoms[b.b-1].element+' order '+b.order;bondOrders[k]=(bondOrders[k]||0)+1;}
  return {sequence:{uniprot_length:seq.length,positions_modeled:positions.length,auth_range:[positions[0],positions.at(-1)],missing_segments:(()=>{const seg=[];let start=positions[0];for(let i=1;i<positions.length;i++){if(positions[i]!==positions[i-1]+1){seg.push([start,positions[i-1]]);start=positions[i];}}seg.push([start,positions.at(-1)]);return seg;})(),mismatches,position600:residues[600]},ligand:{heavy_atoms:lig.length,pdb_elements:formula(lig),pubchem_elements:formula(sdfHeavy),pubchem_total_atoms:na,pubchem_bonds:nb,pubchem_heavy_heavy_bonds:sbonds.filter(b=>satoms[b.a-1].element!=='H'&&satoms[b.b-1].element!=='H').length,sdf_heavy_degree_fingerprint:heavyDegree.filter(x=>x.element!=='H').map(x=>x.element+x.heavyNeighbors).sort(),sdf_bonds:bondOrders,occupancies:[...new Set(lig.map(a=>+a[13]))],mean_B:+(lig.reduce((s,a)=>s+ +a[14],0)/lig.length).toFixed(2)},contacts:{residues:near,n_pairs_4_5A:allContacts.length,closest_20:allContacts.slice(0,20),V600E_min_A:Math.min(...lig.flatMap(d=>prot.filter(p=>+p[16]===600).map(p=>+dist(p,d).toFixed(3))))}};
})()