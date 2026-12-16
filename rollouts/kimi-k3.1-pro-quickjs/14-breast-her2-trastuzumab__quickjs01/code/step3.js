const L=raw.d1.split('\n'), atoms=L.filter(x=>x.startsWith('ATOM  ')).map(x=>({ch:x[21],res:x.slice(17,20).trim(),rn:+x.slice(22,26),el:x.slice(76,78).trim(),n:x.slice(12,16).trim(),x:+x.slice(30,38),y:+x.slice(38,46),z:+x.slice(46,54)}));
const C=atoms.filter(a=>a.ch==='C'&&a.el!=='H'), F=atoms.filter(a=>(a.ch==='A'||a.ch==='B')&&a.el!=='H');
const contacts={A:{},B:{}};let dmin=1e9, pairs=[];
for(const c of C)for(const f of F){const d=Math.hypot(c.x-f.x,c.y-f.y,c.z-f.z); if(d<dmin)dmin=d;if(d<=4.5){const k=f.ch+':'+f.res+f.rn;if(!contacts[f.ch][c.res+c.rn])contacts[f.ch][c.res+c.rn]=[];contacts[f.ch][c.res+c.rn].push(k);pairs.push([c.ch+':'+c.res+c.rn,k,d]);}}
const all=atoms.filter(a=>a.el!=='H'), lig=all.filter(a=>a.ch==='A'||a.ch==='B'), her=all.filter(a=>a.ch==='C');
function minDist(x,y){let m=1e9;for(const a of x)for(const b of y)m=Math.min(m,Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z));return m;}
const cr=[...new Set(pairs.map(x=>x[0]))].sort((a,b)=>+a.match(/\d+/)[0]- +b.match(/\d+/)[0]);
const fr=[...new Set(pairs.map(x=>x[1]))].sort();
({resolution:'2.52 A',heavyAtoms:{HER2:C.length,Fab:F.length},minimumHeavyAtomDistance_A:dmin,contactAtomPairs_LE_4_5A:pairs.length,HER2_contact_residues:cr.length,HER2_residue_range:[cr[0],cr.at(-1)],HER2_contacts:cr,Fab_contact_residues:fr.length,Fab_contacts:fr,lightHeavy_MinDistance_A:minDist(lig.filter(a=>a.ch==='A'),lig.filter(a=>a.ch==='B')),HER2vsLight_MinDistance_A:minDist(her,lig.filter(a=>a.ch==='A')),HER2vsHeavy_MinDistance_A:minDist(her,lig.filter(a=>a.ch==='B'))})