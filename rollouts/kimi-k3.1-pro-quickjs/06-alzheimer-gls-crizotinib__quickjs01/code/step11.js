const sdf=raw.d6, fasta=raw.d4;
const lines=sdf.split(/\r?\n/);
const counts=lines[3];
const na=parseInt(counts.slice(0,3),10), nb=parseInt(counts.slice(3,6),10);
const atoms=lines.slice(4,4+na).map(x=>({e:x.slice(31,34).trim(),x:+x.slice(0,10),y:+x.slice(10,20),z:+x.slice(20,30),charge:x.slice(36,39).trim()}));
const formulaCounts={}; for(const a of atoms) formulaCounts[a.e]=(formulaCounts[a.e]||0)+1;
const elems=Object.keys(formulaCounts); const ordered=['C','H',...elems.filter(e=>e!=='C'&&e!=='H').sort()].filter((e,i,a)=>formulaCounts[e]&&a.indexOf(e)===i);
const formula=ordered.map(e=>e+(formulaCounts[e]>1?formulaCounts[e]:'')).join('');
const weights={H:1.008,C:12.011,N:14.007,O:15.999,F:18.998403,S:32.06,Cl:35.45,P:30.973762,Br:79.904,I:126.90447};
const avgMass=elems.reduce((s,e)=>s+formulaCounts[e]*(weights[e]||0),0);
const props={}; for(let i=0;i<lines.length;i++){const m=lines[i].match(/^>\s*<([^>]+)>/);if(m){props[m[1]]=lines[i+1]||'';}}
const seq=fasta.split(/\r?\n/).filter(x=>!x.startsWith('>')).join('').replace(/\s/g,'');
const aa={};for(const x of seq)aa[x]=(aa[x]||0)+1;
JSON.stringify({rawIDs:Object.keys(raw),fastaHeader:fasta.split(/\r?\n/)[0],sequenceLength:seq.length,sequenceAlphabet:Object.keys(aa).sort(),sequenceCterminal:seq.slice(-30),sdfTitle:lines[0],countsLine:counts,parsedAtoms:na,parsedBonds:nb,formula:formula,averageMass:Math.round(avgMass*1000)/1000,atomCounts:formulaCounts,allZ:Array.from(new Set(atoms.map(a=>a.z))),propertyNames:Object.keys(props),identityProperties:Object.fromEntries(Object.entries(props).filter(([k])=>/IUPAC|CONNECTIVITY|CID|FORMULA|WEIGHT|SMILES|INCHI/i.test(k)))},null,2);