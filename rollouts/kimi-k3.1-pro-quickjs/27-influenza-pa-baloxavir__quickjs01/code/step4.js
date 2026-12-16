function sdfParts(t) {
  const L=t.replace(/\r/g,"").split("\n"), n=+L[3].slice(0,3), b=+L[3].slice(3,6), p={};
  for(let i=4+n+b;i<L.length;i++){
    const m=L[i].match(/^>\s*<([^>]+)>/); if(!m) continue;
    const v=[]; for(i++;i<L.length&&L[i]!=="";i++) v.push(L[i]); p[m[1]]=v.join("\n");
  }
  return {L,n,b,p};
}
const iso={C:12,H:1.00782503223,F:18.99840316273,N:14.00307400443,O:15.99491461957,S:31.9720711744};
const re=/([A-Z][a-z]?)(\d*)/g;
function calcMass(f){let s=0,m;while((m=re.exec(f)))s+=iso[m[1]]*(+m[2]||1);re.lastIndex=0;return s;}
function summarize(t){
  const {L,n,b,p}=sdfParts(t), counts={};
  for(let i=0;i<n;i++){const e=L[4+i].slice(31,34).trim();counts[e]=(counts[e]||0)+1;}
  const seen=new Set(), components=[];
  const adj=Array.from({length:n},()=>[]);
  for(let i=0;i<b;i++){const s=L[4+n+i],a=+s.slice(0,3)-1,c=+s.slice(3,6)-1;(adj[a]??=[]).push(c);(adj[c]??=[]).push(a);}
  for(let i=0;i<n;i++)if(!seen.has(i)){let q=[i],size=0;seen.add(i);while(q.length){const a=q.pop();size++;for(const c of adj[a])if(!seen.has(c)){seen.add(c);q.push(c);}}components.push(size);}
  return {cid:p.PUBCHEM_COMPOUND_CID,formula:p.PUBCHEM_MOLECULAR_FORMULA,
    inchikey:p.PUBCHEM_IUPAC_INCHIKEY,smiles:p.PUBCHEM_SMILES,
    mw:p.PUBCHEM_MOLECULAR_WEIGHT,exact_mass:p.PUBCHEM_EXACT_MASS,
    exact_mass_from_formula:calcMass(p.PUBCHEM_MOLECULAR_FORMULA),
    component_property:p.PUBCHEM_COMPONENT_COUNT,graph_components:components,
    heavy_atoms_calculated:Object.entries(counts).reduce((s,[e,c])=>s+(e==="H"?0:c),0),
    heavy_atom_property:p.PUBCHEM_HEAVY_ATOM_COUNT,charge:p.PUBCHEM_TOTAL_CHARGE,
    stereo:[p.PUBCHEM_ATOM_DEF_STEREO_COUNT,p.PUBCHEM_ATOM_UDEF_STEREO_COUNT],
    hba:p.PUBCHEM_CACTVS_HBOND_ACCEPTOR,hbd:p.PUBCHEM_CACTVS_HBOND_DONOR,
    rotatable:p.PUBCHEM_CACTVS_ROTATABLE_BOND,tpsa:p.PUBCHEM_CACTVS_TPSA,xlogp:p.PUBCHEM_XLOGP3_AA};
}
const A=summarize(raw.d1),B=summarize(raw.d2);
const deltaMass=(+A.exact_mass)-(+B.exact_mass);
JSON.stringify({marboxil:A,baloxavir:B,
  checks:{distinct_cids:A.cid!==B.cid,distinct_inchikeys:A.inchikey!==B.inchikey,
    formula_mass_difference:deltaMass,C3H4O3_calculated_mass:calcMass("C3H4O3"),
    difference_matches_C3H4O3:Math.abs(deltaMass-calcMass("C3H4O3"))<1e-6}},null,2);