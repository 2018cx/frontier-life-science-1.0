const L=raw.d1.split('\n');
const A=L.filter(x=>/^(ATOM  |HETATM)/.test(x)&&!['H','D'].includes(x.slice(76,78).trim()));
const xyz=l=>[+l.slice(30,38),+l.slice(38,46),+l.slice(46,54)];
const lig=A.filter(x=>x.startsWith('HETATM')&&x.slice(17,20).trim()==='STI'&&x.slice(21,22)==='A');
const prot=A.filter(x=>x.startsWith('ATOM')&&x.slice(21,22)==='A');
const contacts=[];for(const a of prot)for(const b of lig){const p=xyz(a),q=xyz(b),d=Math.hypot(...p.map((v,i)=>v-q[i]));if(d<4.01)contacts.push({r:a.slice(17,20).trim()+a.slice(22,26).trim(),a:a.slice(12,16).trim(),l:b.slice(12,16).trim(),d:+d.toFixed(2)})}
const by={};for(const c of contacts){const k=c.r;(by[k]??=[]).push(c)}
const minmax={};for(const ch of ['A','B']){const rs=prot.filter(x=>x.slice(21,22)===ch).map(x=>+x.slice(22,26));minmax[ch]=[Math.min(...rs),Math.max(...rs)]}
const formula={};for(const x of lig){const e=x.slice(76,78).trim();formula[e]=(formula[e]||0)+1}
const dfg=prot.filter(x=>['ASP','PHE','GLY'].includes(x.slice(17,20).trim())&&+x.slice(22,26)>=140&&+x.slice(22,26)<=200&&x.slice(12,16).trim()==='CA').map(x=>x.slice(17,26).trim());
JSON.stringify({dbref:L.filter(x=>x.startsWith('DBREF')).join('\n'),seqadv:L.filter(x=>x.startsWith('SEQADV')).join('\n'),range:minmax,ligandAtoms:lig.length,formula,dfgCandidates:dfg,contacts:Object.entries(by).map(([r,c])=>({residue:r,min:Math.min(...c.map(x=>x.d)),pairs:c.map(x=>x.a+'-'+x.l+':'+x.d).join(',')})).sort((a,b)=>a.min-b.min)},null,2)