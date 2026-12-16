const pl=raw.d1.split(/\n/);
function atom(l){return {serial:+l.slice(6,11),name:l.slice(12,16).trim(),res:l.slice(17,20),chain:l.slice(21),num:+l.slice(22,26),el:l.slice(76,78).trim(),x:+l.slice(30,38),y:+l.slice(38,46),z:+l.slice(46,54),b:+l.slice(60,66),occ:+l.slice(54,60)}}
const heavy=pl.filter(x=>/^(ATOM  |HETATM)/.test(x)&&x.slice(76,78).trim()!=='H').map(atom);
const lig=heavy.filter(a=>a.res==='LB7'&&a.chain==='A');
const prot=heavy.filter(a=>l=>0);
const pa=heavy.filter(a=>/^(ATOM  )/.test('ATOM  ')&&false);
const pro=pl.filter(x=>x.startsWith('ATOM  ')).map(atom).filter(a=>a.el!=='H');
const contacts={};
for(const a of pro){let dmin=1e9,near='';for(const b of lig){const d=Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z);if(d<dmin){dmin=d;near=b.name}}if(dmin<=4.5){const k=a.chain+' '+a.res+' '+a.num;contacts[k]=Math.min(dmin,contacts[k]||99)}}
const sdf=raw.d2.split(/\n/);
const elems={};for(const l of sdf.slice(4,4+53)){const e=l.slice(31,34).trim();elems[e]=(elems[e]||0)+1}
const ligEl={};for(const a of lig){ligEl[a.el]=(ligEl[a.el]||0)+1}
const result={
 pdbResolution:pl.find(x=>x.includes('RESOLUTION.')),
 ligandChainA:{heavyAtoms:lig.length,elements:ligEl,occupancyRange:[Math.min(...lig.map(a=>a.occ)),Math.max(...lig.map(a=>a.occ))],B:[Math.min(...lig.map(a=>a.b)),Math.max(...lig.map(a=>a.b))]},
 deucravacitinibSDF:{atoms:sdf[3],elements:elems,records:sdf.filter(x=>x.startsWith('>'))},
 contactsWithin4_5A:Object.entries(contacts).sort((a,b)=>a[1]-b[1]),
 crystalOtherComponents:[...new Set(heavy.filter(a=>a.res!=='LB7'&&a.res!=='HOH').map(a=>a.res))],
 crystalRemarks:pl.filter(x=>/REMARK 465|REMARK 470/.test(x)).slice(0,40)
};
result;