const L=raw.d4.split('\n');
const meta=L.filter(x=>/^(TITLE|COMPND|SOURCE|EXPDTA|REMARK   2 RESOLUTION|HETNAM|FORMUL|DBREF)/.test(x)).join('\n');
const hetNames=L.filter(x=>x.startsWith('HETNAM')).join('\n');
const L5=raw.d5.split('\n'), seq=L5.slice(1).join('');
const atoms=L.filter(x=>/^(ATOM  |HETATM)/.test(x)&&!['H','D'].includes(x.slice(76,78).trim()));
const ligands={}; for(const x of atoms.filter(x=>x.startsWith('HETATM'))){const k=x.slice(17,20).trim()+'/'+x.slice(21,22)+'/'+x.slice(22,26).trim();(ligands[k]??=[]).push(x)}
const ligSummary=Object.entries(ligands).filter(([k,v])=>!['HOH','CL','SO4'].includes(k.split('/')[0])).map(([k,v])=>({ligand:k,atoms:v.length,elements:Object.fromEntries([...new Set(v.map(x=>x.slice(76,78).trim()))].map(e=>[e,v.filter(x=>x.slice(76,78).trim()===e).length]))}));
const chains=[...new Set(atoms.filter(x=>x.startsWith('ATOM')).map(x=>x.slice(21,22)))];
const dfg=atoms.filter(x=>x.startsWith('ATOM')&&x.slice(12,16).trim()==='CA'&&['ASP','PHE','GLY'].includes(x.slice(17,20).trim())&&+x.slice(22,26)>=375&&+x.slice(22,26)<=390).map(x=>x.slice(21,22)+':'+x.slice(17,26).trim());
const xyz=l=>[+l.slice(30,38),+l.slice(38,46),+l.slice(46,54)];
const contacts={};
for(const [k,v] of Object.entries(ligands)){
 if(['HOH','CL','SO4'].includes(k.split('/')[0]))continue; const ch=k.split('/')[1], p=atoms.filter(x=>x.startsWith('ATOM')&&x.slice(21,22)===ch); const by={};
 for(const a of p)for(const b of v){const d=Math.hypot(...xyz(a).map((z,i)=>z-xyz(b)[i]));if(d<4.01){const r=a.slice(17,20).trim()+a.slice(22,26).trim();(by[r]??=[]).push(d)}}
 contacts[k]=Object.entries(by).map(([r,d])=>({r,min:+Math.min(...d).toFixed(2)})).sort((a,b)=>a.min-b.min).slice(0,16);
}
const kinase=seq.slice(220,515);
JSON.stringify({humanABL:{length:seq.length,sequenceStart:seq.slice(0,30),kinase229_515:kinase,has381DFG:seq.slice(380,383)},meta,hetNames,ligSummary,dfg,contacts},null,2)