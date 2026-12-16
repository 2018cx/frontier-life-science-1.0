const lines=raw.d8.split('\n');
const basic=lines.filter(x=>/^(TITLE|COMPND|SOURCE|KEYWDS|EXPDTA|REMARK   2|DBREF|SEQADV|HET |HETNAM|FORMUL|SITE)/.test(x)).join('\n');
const atoms=lines.filter(x=>/^(ATOM  |HETATM)/.test(x));
const ligIds=[...new Set(lines.filter(x=>/^HET /.test(x)).map(x=>x.slice(12,15).trim()))];
const ligand=atoms.filter(x=>ligIds.includes(x.slice(17,20).trim()) && x.slice(0,6).trim()==='HETATM');
const prot=atoms.filter(x=>x.startsWith('ATOM'));
const coords=a=>[+a.slice(30,38),+a.slice(38,46),+a.slice(46,54)];
let contacts=[];
if(ligand.length){for(const p of prot){const pc=coords(p);let md=1e9;for(const l of ligand){const lc=coords(l);const d=Math.hypot(pc[0]-lc[0],pc[1]-lc[1],pc[2]-lc[2]);if(d<md)md=d;}if(md<=4.5)contacts.push({res:p.slice(17,26).trim(),chain:p.slice(21,22),minA:+md.toFixed(2)});}}
contacts=[...new Map(contacts.map(x=>[x.chain+x.res,x])).values()];
({basic, ligandAtoms:ligand.length, ligand:ligand.slice(0,4).join('\n'), contacts});