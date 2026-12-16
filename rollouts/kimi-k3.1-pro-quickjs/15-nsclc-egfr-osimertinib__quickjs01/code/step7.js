const L=raw.d6.split('\n');
const a=L.filter(x=>/^(ATOM  |HETATM)/.test(x));
const xyz=x=>[+x.slice(30,38),+x.slice(38,46),+x.slice(46,54)];
const dist=(x,y)=>Math.hypot(...xyz(x).map((v,i)=>v-xyz(y)[i]));
const het=a.filter(x=>x.slice(0,6)==='HETATM');
const ids=[...new Set(het.map(x=>x.slice(17,20).trim()))];
const lig=het.filter(x=>!['HOH','SO4','GOL','EDO','DMS','CL','NA','MG'].includes(x.slice(17,20).trim()));
const pr=a.filter(x=>x.slice(0,6)==='ATOM  '&&x[76]!=='H'&&x.slice(76,78).trim()!=='H');
const map=new Map();for(const p of pr)for(const q of lig){const d=dist(p,q);if(d<4){const k=p.slice(17,26).trim();if(!map.has(k)||d<map.get(k).d)map.set(k,{res:k,d:+d.toFixed(2)})}}
const sg=a.filter(x=>x.slice(12,16).trim()==='SG'&&x.slice(17,20)==='CYS');
const cys=[];for(const p of sg)for(const q of lig){const d=dist(p,q);if(d<4)cys.push({p:p.slice(12,27),q:q.slice(0,26),d})}
const links=L.filter(x=>/^LINK/.test(x));
const rows=L.filter(x=>/^(SEQADV|HETNAM|FORMUL)/.test(x));
JSON.stringify({records:L.filter(x=>/^(TITLE|COMPND|EXPDTA|REMARK   2 RESOLUTION)/.test(x)),ligandIDs:ids,nLigAtoms:lig.length,contacts:[...map.values()].sort((x,y)=>x.d-y.d).slice(0,30),cys,links,rows:rows.slice(0,60)},null,2);