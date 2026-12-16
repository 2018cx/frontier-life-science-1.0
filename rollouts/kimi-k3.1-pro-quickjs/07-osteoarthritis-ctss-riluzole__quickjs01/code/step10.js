const cif=raw.d3, fasta=raw.d5, sdf=raw.d7, ctrl=raw.d6;
const lines=cif.split(/\r?\n/);
const pick=(re)=>lines.filter(x=>re.test(x)).slice(0,30);
// Parse SDF atom/bond identity without external toolkits.
function parseSDF(s){const L=s.split(/\r?\n/), n=+L[3].slice(0,3), nb=+L[3].slice(3,6);let atoms=[];for(let i=0;i<n;i++){let p=L[4+i].trim().split(/\s+/);atoms.push({el:p[3],x:+p[0],y:+p[1],z:+p[2]});}let bonds=[];for(let i=0;i<nb;i++){let p=L[4+n+i].trim().split(/\s+/).map(Number);bonds.push({a:p[0]-1,b:p[1]-1,o:p[2]});}let counts={};atoms.forEach(a=>counts[a.el]=(counts[a.el]||0)+1);let heavy=atoms.length;return {n,nb,counts,bonds,atoms};}
const R=parseSDF(sdf), C=parseSDF(ctrl);
// Sequence-derived catalytic region and composition.
const seq=fasta.split('\n').slice(1).join('').replace(/\s/g,'');
const motifs=[...seq.matchAll(/C.GACWAFSAVGALEAQLKLKTGKLVSLSAQNLVDCSTEKYGNKGCNGGFMTTAFQYIIDNKGIDSDASYPYKAMDQKCQYDSKYRAATCSKYTELPYGREDVLKEAVANKGPVSVGVDARHPSFFLYRSGVYYEP/g)].map(m=>({start:m.index+1,length:m[0].length}));
// Extract atom_site loop by positional column labels.
let loopStart=lines.findIndex(x=>x.trim()==='loop_' && lines.slice(lines.indexOf(x)+1,lines.indexOf(x)+3).some(y=>y.includes('_atom_site.')));
// More robust: find the loop whose first field is atom_site group.
loopStart=lines.findIndex((x,i)=>x.trim()==='_atom_site.group_PDB');
let headers=[];for(let i=loopStart;i<lines.length&&lines[i].startsWith('_atom_site.');i++)headers.push(lines[i].trim());
let atomRows=[];for(let i=loopStart+headers.length;i<lines.length;i++){let s=lines[i];if(!s||s.startsWith('#')||s.startsWith('_')||s==='loop_')break;if(/^(ATOM|HETATM)\s/.test(s))atomRows.push(s.trim().split(/\s+/));else if(atomRows.length)break;}
let hi=Object.fromEntries(headers.map((h,i)=>[h.replace('_atom_site.',''),i]));
let atoms=atomRows.map(p=>({record:p[hi.group_PDB],serial:+p[hi.id],atom:p[hi.label_atom_id],res:p[hi.label_comp_id],chain:p[hi.label_asym_id],resi:+p[hi.label_seq_id],x:+p[hi.Cartn_x],y:+p[hi.Cartn_y],z:+p[hi.Cartn_z],authChain:p[hi.auth_asym_id],authResi:p[hi.auth_seq_id],authComp:p[hi.auth_comp_id]})).filter(a=>Number.isFinite(a.x));
let ligands={};atoms.filter(a=>a.record==='HETATM'&&!['HOH'].includes(a.res)).forEach(a=>{let k=[a.res,a.chain,a.resi].join(':');(ligands[k]??=[]).push(a)});
function dist(a,b){return Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z)}
let prot=atoms.filter(a=>a.record==='ATOM');
let contacts=Object.fromEntries(Object.entries(ligands).map(([k,aa])=>{let near=prot.filter(p=>aa.some(l=>dist(p,l)<=4)).map(p=>({res:p.res,chain:p.chain,resi:p.resi,atom:p.atom,min:Math.min(...aa.map(l=>dist(p,l)))}));let uniq={};near.forEach(p=>{let key=[p.res,p.chain,p.resi].join(':');if(!uniq[key]||p.min<uniq[key].min)uniq[key]=p});return [k,{natoms:aa.length,near:Object.values(uniq).sort((a,b)=>a.min-b.min)}]}));
let out={cif_title:pick(/^_struct.title|^_citation.title|^_entity.pdbx_description|^_chem_comp.name|^_exptl.method|^_refine.ls_d_res_high|^_struct_keywords.pdbx_keywords/),nAtomRows:atoms.length,ligandCounts:Object.fromEntries(Object.entries(ligands).map(([k,v])=>[k,v.length])),contacts,riluzole:{counts:R.counts,heavy:R.heavy,bonds:R.bonds,atoms:R.atoms},control:{counts:C.counts,heavy:C.heavy,bonds:C.bonds},ctss:{length:seq.length,activeRegion:motifs}};
JSON.stringify(out,null,2);