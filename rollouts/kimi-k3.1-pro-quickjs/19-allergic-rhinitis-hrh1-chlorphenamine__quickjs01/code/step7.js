const pdb=raw.d3.split(/\r?\n/);
const het={}; for(const l of pdb){if(l.startsWith('HETATM')){const r=l.slice(17,20).trim(),c=l.slice(21,22),n=l.slice(22,26).trim(); (het[r+'|'+c+'|'+n]??=[]).push(l);}}
const seqres=pdb.filter(l=>l.startsWith('SEQRES')).map(l=>l.trim());
const comp=pdb.filter(l=>/^(TITLE|COMPND|HET |HETNAM|REMARK   2 RESOLUTION)/.test(l)).map(l=>l.trim());
const sdf=raw.d6.split(/\r?\n/); const n=+sdf[3].slice(0,3),nb=+sdf[3].slice(3,6);
const atoms=sdf.slice(4,4+n).map(l=>({el:l.slice(31,34).trim(),xyz:[31,39,47].map(k=>+l.slice(k,k+8))}));
const bonds=sdf.slice(4+n,4+n+nb).map(l=>[+l.slice(0,3),+l.slice(3,6),+l.slice(6,9)]);
({pdb_headers:comp.slice(0,30),hetero_groups:Object.fromEntries(Object.entries(het).map(([k,v])=>[k,{atoms:v.length,first:v[0]}])),sequence_records:seqres.slice(0,15),chlorphenamine:{cid:2725,atoms:n,bonds:nb,elements:atoms.reduce((a,x)=>(a[x.el]=(a[x.el]||0)+1,a),{}),bond_types:bonds.reduce((a,x)=>(a[x[2]]=(a[x[2]]||0)+1,a),{})}});