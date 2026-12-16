const s=raw.d1, lines=s.split('\n');
const meta=lines.filter(x=>/^(TITLE|COMPND|SOURCE|KEYWDS|EXPDTA|REMARK   2 RESOLUTION|HETNAM|FORMUL|SEQRES)/.test(x)).join('\n');
const atoms=lines.filter(x=>/^(ATOM  |HETATM)/.test(x));
const het={}; for(const l of atoms.filter(x=>x.startsWith('HETATM'))){const k=l.slice(17,20).trim()+' '+l.slice(21,22)+' '+l.slice(22,26).trim(); (het[k]??=[]).push(l)}
const lig=Object.keys(het).filter(k=>k.startsWith('STI'));
let out={lines:lines.length,atomRecords:atoms.length,hetGroups:Object.fromEntries(Object.entries(het).map(([k,v])=>[k,v.length])),meta};
if(lig.length){
 const L=het[lig[0]], heavy=L.filter(x=>!['H','D'].includes(x.slice(76,78).trim()));
 const prot=atoms.filter(x=>x.startsWith('ATOM')&&!['H','D'].includes(x.slice(76,78).trim()));
 const xyz=l=>[+l.slice(30,38),+l.slice(38,46),+l.slice(46,54)];
 const contacts=[];
 for(const a of prot) for(const b of heavy){const p=xyz(a),q=xyz(b),d=Math.hypot(...p.map((v,i)=>v-q[i])); if(d<=4.5)contacts.push({protein:a.slice(12,16).trim()+':'+a.slice(17,27).trim(),ligand:b.slice(12,16).trim(),distance:+d.toFixed(2),chain:a.slice(21,22)})}
 const grouped={}; for(const c of contacts){const k=c.protein.split(':')[1]+'/'+c.chain; (grouped[k]??=[]).push(c.distance)}
 out.ligand=lig[0];out.contacts=Object.entries(grouped).map(([res,ds])=>({res,min:Math.min(...ds),n:ds.length})).sort((a,b)=>a.min-b.min);
}
JSON.stringify(out,null,2)