(() => {
  const L = raw.d1.split(/\r?\n/), het = L.filter(x => x.startsWith("HETATM "));
  const lig = het.map(x => x.trim().split(/\s+/)).filter(a => a[3] === "FB2");
  const protein = L.filter(x => x.startsWith("ATOM ")).map(x => x.trim().split(/\s+/));
  const dist = (a,b) => Math.hypot(+a[10]-+b[10], +a[11]-+b[11], +a[12]-+b[12]);
  const contacts = [];
  for (const a of protein) for (const b of lig) { const d=dist(a,b); if(d<=4.5) contacts.push({protein:a[5]+" "+a[8]+" "+a[2],drug:b[2],distance_A:+d.toFixed(2)}); }
  contacts.sort((x,y)=>x.distance_A-y.distance_A);
  const byRes={}; for(const c of contacts){(byRes[c.protein]??=[]).push(c.distance_A)}
  const chem = [], connect = [];
  for (let i=0;i<L.length;i++) {
    if (/^_chem_comp\.(id|name|type|formula)/.test(L[i])) chem.push(L[i]);
    if (/^_struct_conn\./.test(L[i])) connect.push(L[i]);
  }
  const meta = L.filter(x => /^_(struct\.title|exptl\.method|refine\.ls_d_res_high|cell\.length|symmetry\.)/.test(x));
  const sdfLines=raw.d6.split(/\r?\n/), countsLine=sdfLines[3], nAtom=+countsLine.slice(0,3), nBond=+countsLine.slice(3,6);
  const formula={}; for(let i=0;i<nAtom;i++){const e=sdfLines[4+i].trim().split(/\s+/)[3];formula[e]=(formula[e]||0)+1}
  const ligNames=[...new Set(het.map(x=>x.trim().split(/\s+/)[3]))];
  return {metadata:meta, ligand_codes:ligNames, ligand_atom_count:lig.length, ligand_atoms:lig.map(a=>[a[2],a[3],a[4],a[8],a[10],a[11],a[12]]), contact_count:contacts.length, residues_within_4_5A:Object.fromEntries(Object.entries(byRes).map(([k,v])=>[k,Math.min(...v)])), closest_contacts:contacts.slice(0,20), pdb_chem_comp:chem, drug_pubchem:{nAtom,nBond,heavy_atom_formula:formula}};
})()