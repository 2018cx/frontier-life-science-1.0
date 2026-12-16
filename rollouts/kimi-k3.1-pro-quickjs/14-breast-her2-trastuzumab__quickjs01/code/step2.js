const t=raw.d1, L=t.split('\n');
const comp=L.filter(x=>/^(COMPND|SOURCE|EXPDTA|REMARK   2 RESOLUTION)/.test(x)).join('\n');
const chains={}; for(const x of L){if(x.startsWith('ATOM  ')){const c=x[21];(chains[c]??=new Set()).add(x.slice(17,20).trim()+' '+x.slice(22,26).trim());}}
const seqres={}; for(const x of L){if(x.startsWith('SEQRES')){const c=x[11];(seqres[c]??=[]).push(...x.slice(19).trim().split(/\s+/));}}
const out={metadata:comp,atomChains:Object.fromEntries(Object.entries(chains).map(([c,s])=>[c,{residues:s.size,examples:[...s].slice(0,5)}])),seqres:Object.fromEntries(Object.entries(seqres).map(([c,a])=>[c,{length:a.length,N:a.slice(0,15),C:a.slice(-15)}]))};out