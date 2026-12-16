const aa = raw.d2.split(/\r?\n/).slice(1).join("").trim();
const s = raw.d1.split(/\r?\n/);
const countsLine = s[3];
const nAtoms = +countsLine.slice(0,3), nBonds = +countsLine.slice(3,6);
const atoms = s.slice(4,4+nAtoms).map((l,i)=>({index:i+1,x:+l.slice(0,10),y:+l.slice(10,20),z:+l.slice(20,30),element:l.slice(31,34).trim(),chargeCode:l.slice(36,39).trim()}));
const bonds = s.slice(4+nAtoms,4+nAtoms+nBonds).map(l=>({a:+l.slice(0,3),b:+l.slice(3,6),order:+l.slice(6,9)}));
const elemCounts={}; for(const a of atoms) elemCounts[a.element]=(elemCounts[a.element]||0)+1;
const weights={C:12.011,H:1.008,N:14.007,O:15.999};
const mass=Object.entries(elemCounts).reduce((v,[e,n])=>v+n*(weights[e]||0),0);
const formula=["C","H","N","O"].filter(e=>elemCounts[e]).map(e=>e+(elemCounts[e]>1?elemCounts[e]:"")).join("");
const coordRange={}; for(const k of ["x","y","z"]){const v=atoms.map(a=>a[k]);coordRange[k]=[Math.min(...v),Math.max(...v)];}
const cycleRank=nBonds-nAtoms+1;
const motif="GESGAGKT";
const motifPositions=[]; for(let i=0;(i=aa.indexOf(motif,i))>=0;i++) motifPositions.push(i+1);
const nterm=aa.slice(0,220);
function field(cif,tag){
 const ls=cif.split(/\r?\n/),i=ls.findIndex(l=>l.startsWith(tag));
 if(i<0)return null;
 const rest=ls[i].slice(tag.length).trim();
 if(rest)return rest;
 if(ls[i+1]&&ls[i+1].startsWith(";")){
  const out=[ls[i+1].slice(1)]; for(let j=i+2;j<ls.length&&ls[j]!==";";j++)out.push(ls[j]); return out.join(" ");
 }
 return null;
}
function structureControl(cif,id){
 const ls=cif.split(/\r?\n/);
 const coord=ls.filter(l=>/^(ATOM|HETATM)/.test(l));
 const comps=[...new Set(coord.map(l=>l.split(/\s+/)[5]))];
 const aaSet=new Set(["ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL"]);
 return {id,title:field(cif,"_struct.title"),method:field(cif,"_exptl.method"),entityDescriptions:[...cif.matchAll(/^_entity\.pdbx_description\s+(.+)/g)].map(x=>x[1]),coordinateRows:coord.length,nonAminoAcidComponents:comps.filter(x=>!aaSet.has(x)),mavacamtenNameOccurs:/mavacamten/i.test(cif),myh7Motor12merPresent:/GESGAGKTVNTK/.test(cif)};
}
JSON.stringify({
 MYH7:{uniprotHeader:raw.d2.split("\n")[0],sequenceLength:aa.length,motorPloopMotif:motif,motifPositions1Based:motifPositions,motifContext:aa.slice(motifPositions[0]-11,motifPositions[0]+19),first30:aa.slice(0,30),last30:aa.slice(-30)},
 mavacamtenSDF:{pubchemCID:s[0],atoms:nAtoms,bonds:nBonds,elementCounts:elemCounts,formulaFromAtomList:formula,averageMassFromAtomList:+mass.toFixed(3),connectedGraphCycleRank:cycleRank,coordinateRanges:coordRange,definedAtomStereocenters:(raw.d1.match(/PUBCHEM_ATOM_DEF_STEREO_COUNT>\s*\n(\d+)/)||[])[1],heavyAtomCount:(raw.d1.match(/PUBCHEM_HEAVY_ATOM_COUNT>\s*\n(\d+)/)||[])[1],componentCount:(raw.d1.match(/PUBCHEM_COMPONENT_COUNT>\s*\n(\d+)/)||[])[1]},
 negativeStructureControls:[structureControl(raw.d3,"8EFU"),structureControl(raw.d5,"5N0G"),structureControl(raw.d7,"7K3C"),structureControl(raw.d9,"6CJZ")]
},null,2)