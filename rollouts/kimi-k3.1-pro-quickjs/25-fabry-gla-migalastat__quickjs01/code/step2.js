const f=raw.d1;
const seq=f.split('\n').filter(x=>x&&!x.startsWith('>')).join('').trim();
const residues=['D170','D231','W209','C142','C172','E203','K168','R227','R363','D92','D93'];
JSON.stringify({header:f.split('\n')[0],length:seq.length,mature_length:seq.length-31,positions:Object.fromEntries(residues.map(x=>[x,seq[Number(x.slice(1))-1]])),cysteines:[...seq.matchAll(/C/g)].map(m=>m.index+1),has_stop:f.includes('*')});