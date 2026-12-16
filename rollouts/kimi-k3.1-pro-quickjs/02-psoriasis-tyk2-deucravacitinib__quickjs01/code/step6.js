const lines=raw.d1.split(/\n/);
const sample=lines.find(x=>x.includes('LB7'));
const info={sample, length:sample.length, chars:[...sample].map((c,i)=>i+': '+c).slice(0,85), atomLines:lines.filter(x=>x.startsWith('ATOM')).length, hetLines:lines.filter(x=>x.startsWith('HETATM')).length, tyk2fastaLookup:'Q9NSY1 returned BMP2K, not TYK2; needs correcting', bondSample:raw.d1.split(/\n/).filter(x=>x.startsWith('CONECT')).slice(0,10)};
info;