const s=raw.d1;
const lines=s.split(/\r?\n/);
const n=+lines[3].slice(0,3);
const atoms=lines.slice(4,4+n).map(l=>({x:+l.slice(0,10),y:+l.slice(10,20),z:+l.slice(20,30),el:l.slice(31,34).trim()}));
const counts={}; atoms.forEach(a=>counts[a.el]=(counts[a.el]||0)+1);
const heavyLines=lines.filter(l=>/isotope|atom|molecular|weight|SMILES|InChI|synonym/i.test(l));
({bytes:s.length,cid:lines[0],atoms:n,counts,heavyAtom:atoms.filter(a=>a.el!=='H').length,tail:lines.slice(4+2*n).join('\n').slice(0,5000),properties:heavyLines.slice(0,30)});