// Sequence identity between UniProt HRH1 and the ordered receptor segment in 3RZE.
const three={A:'ALA',C:'CYS',D:'ASP',E:'GLU',F:'PHE',G:'GLY',H:'HIS',I:'ILE',K:'LYS',L:'LEU',M:'MET',N:'ASN',P:'PRO',Q:'GLN',R:'ARG',S:'SER',T:'THR',V:'VAL',W:'TRP',Y:'TYR'};
const up=raw.d1.split(/\r?\n/).slice(1).join('').replace(/\s/g,'');
const sr=raw.d3.split(/\r?\n/).filter(x=>x.startsWith('SEQRES')).flatMap(x=>x.slice(19).trim().split(/\s+/)).map(x=>three[x]).join('');
let best={score:-1}; for(let off=-80;off<80;off++){let m=0,n=0;for(let i=0;i<sr.length;i++){const j=i-off;if(j>=0&&j<up.length){if(sr[i]===up[j])m++;n++;}}if(n>150&&m/n>best.score)best={score:m/n,matches:m,compared:n,offset:off};}
// Parse doxepin SDF and compare its heavy-atom graph with chlorphenamine.
function mol(s){const a=s.split(/\r?\n/),n=+a[3].slice(0,3),b=+a[3].slice(3,6);const atoms=a.slice(4,4+n).map(l=>l.slice(31,34).trim());const bonds=a.slice(4+n,4+n+b).map(l=>[+l.slice(0,3)-1,+l.slice(3,6)-1,+l.slice(6,9)]);return {atoms,bonds};}
function wl(m){let lab=m.atoms.map(x=>x);for(let k=0;k<4;k++){const adj=m.atoms.map(()=>[]);m.bonds.forEach(([i,j,t])=>{adj[i].push(j+':'+t);adj[j].push(i+':'+t)});const rawlab=lab.map((x,i)=>x+'['+adj[i].sort().join(',')+']');const uniq=[...new Set(rawlab)].sort();lab=rawlab.map(x=>String(uniq.indexOf(x)));}return [...new Set(lab)].sort().join(',');}
const cp=mol(raw.d6),dx=mol(raw.d8);
const cpF=cp.atoms.filter(x=>x!=='H').sort().join(','),dxF=dx.atoms.filter(x=>x!=='H').sort().join(',');
({uniprot_length:up.length,pdb_chain_length:sr.length,sequence_alignment:best,chlorphenamine_formula_graph:cpF,doxepin_formula_graph:dxF,WL_graph_hash_equal:wl(cp)===wl(dx),cp_hash:wl(cp),dx_hash:wl(dx),source_ids:Object.keys(raw)});