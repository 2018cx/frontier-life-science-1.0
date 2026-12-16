const lines=raw.d1.split('\n');
const het={}; for(const l of lines){if(l.startsWith('HETNAM')||l.startsWith('HETSYN')||l.startsWith('FORMUL')||l.startsWith('COMPND')) het[l.slice(0,6)]=(het[l.slice(0,6)]||'')+l+'\n';}
const atoms=lines.filter(l=>/^(ATOM  |HETATM)/.test(l));
const hetNames=[...new Set(atoms.filter(l=>l.startsWith('HETATM')).map(l=>l.slice(17,20).trim()))];
const ibu=atoms.filter(l=>l.startsWith('HETATM')&&l.slice(17,20).trim()==='IBP');
const xyz=l=>[+l.slice(30,38),+l.slice(38,46),+l.slice(46,54)];
const near={};
for(const h of ibu){const k=h.slice(20,22).trim()+' '+h.slice(12,16).trim();const p=xyz(h);let a=[];
 for(const l of atoms){if(!l.startsWith('ATOM'))continue;const q=xyz(l);const d=Math.hypot(p[0]-q[0],p[1]-q[1],p[2]-q[2]);if(d<=4.5)a.push({res:l.slice(17,20).trim()+l.slice(22,26).trim(),atom:l.slice(12,16).trim(),d:+d.toFixed(2)});}
 near[k]=a.sort((x,y)=>x.d-y.d).slice(0,12);}
({title:lines.filter(l=>l.startsWith('TITLE')).map(l=>l.slice(10).trim()).join(' '),hetNames,ibuprofenAtoms:ibu.length,ibuprofenChains:[...new Set(ibu.map(l=>l[21]))],ibuElements:ibu.map(l=>[l.slice(12,16).trim(),l.slice(76,78).trim(),l[21],l.slice(22,26).trim()]),headerSamples:het,contacts:near});