const fasta=raw.d9, seq=fasta.split(/\n/).slice(1).join('');
const pl=raw.d1.split(/\n/);
const res3={ALA:'A',ARG:'R',ASN:'N',ASP:'D',CYS:'C',GLN:'Q',GLU:'E',GLY:'G',HIS:'H',ILE:'I',LEU:'L',LYS:'K',MET:'M',PHE:'F',PRO:'P',SER:'S',THR:'T',TRP:'W',TYR:'Y',VAL:'V'};
const residues={};
for(const l of pl.filter(x=>x.startsWith('ATOM  ')&&x.slice(21,22)==='A')){const n=l.slice(22,26).trim();residues[n]=res3[l.slice(17,20).trim()]||'X'}
const keys=Object.keys(residues).map(Number).sort((a,b)=>a-b), diffs=[];
for(const n of keys){const i=n-1;if(seq[i]!==residues[n])diffs.push({resnum:n,observed:residues[n],uniprot:seq[i]})}
// Compare PDB ligand connectivity to SDF connectivity via element-labelled graph invariants.
const het=pl.filter(x=>x.startsWith('HETATM')&&x.slice(17,20).trim()==='LB7'&&x.slice(21,22)==='A');
const pdbAtoms={};for(const l of het){const s=+l.slice(6,11);if(l.slice(76,78).trim()!=='H')pdbAtoms[s]={el:l.slice(76,78).trim(),name:l.slice(12,16).trim()}}
const adj={};for(const s of Object.keys(pdbAtoms))adj[s]=[];
for(const l of pl.filter(x=>x.startsWith('CONECT'))){const nums=l.slice(6).trim().split(/\s+/).map(Number);for(const b of nums.slice(1))if(pdbAtoms[nums[0]]&&pdbAtoms[b]){adj[nums[0]].push(b);adj[b].push(nums[0])}}
const pdbHeavyDegrees=Object.values(adj).map(a=>a.length).sort((a,b)=>a-b);
// SDF bonds use atom order, retrieve heavy-heavy degree multiset.
const sl=raw.d2.split(/\n/), sd=[];for(let i=0;i<53;i++)sd[i]=0;
for(const l of sl.slice(4+53,4+53+56)){const a=+l.slice(0,3)-1,b=+l.slice(3,6)-1;sd[a]++;sd[b]++}
// canonicalize element-specific heavy degrees excluding hydrogens
const elDeg={};for(const [s,a] of Object.entries(pdbAtoms)){(elDeg[a.el]??=[]).push(adj[s].length)}for(const e of Object.keys(elDeg))elDeg[e].sort((a,b)=>a-b);
const sdfElDeg={};for(let i=0;i<31;i++){const e=sl[4+i].slice(31,34).trim();(sdfElDeg[e]??=[]).push(sd[i])}for(const e of Object.keys(sdfElDeg))sdfElDeg[e].sort((a,b)=>a-b);
// ligand identity exact graph comparison in element-labelled heavy-atom degree signature, not full canonical matching
({uniprotLength:seq.length,pdbChainAResidueRange:[keys[0],keys.at(-1)],pdbObservedResidues:keys.length,mismatches:diffs,heavyConnectivity:{pdb:elDeg,sdf:sdfElDeg,identical:JSON.stringify(elDeg)===JSON.stringify(sdfElDeg)},domains:{JH2_residues_575_869:'structure fragment per header',JH1_region:'residues ~875-1182 beyond construct'}});