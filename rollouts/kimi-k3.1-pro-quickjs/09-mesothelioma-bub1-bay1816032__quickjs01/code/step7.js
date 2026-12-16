const c=raw.d4,s=raw.d1,u=raw.d2,L=c.split('\n');
const keys=L.filter(x=>/^_(struct|exptl|entity|refine|cell|symmetry|pdbx_struct_assembly|citation)\./.test(x));
const info=L.filter(x=>/BUB1|O43683|inhib|BAY|checkpoint|P43683/.test(x)).slice(0,100);
const nonpoly=L.filter(x=>/ non-polymer /.test(x)).slice(0,40);
const props=[]; for(let i=0;i<s.length;i++){const a=safe=>0;}
let fields={},p=s.split(/^> </m).slice(1); for(const z of p){let n=z.split('>')[0],v=z.split('\n').slice(1).join('\n').replace(/\n\n$/,'');fields[n]=v}
// elementary SDF sanity checks
const lines=s.split('\n'),na=parseInt(lines[3].slice(0,3)),nb=parseInt(lines[3].slice(3,6));
const atoms=lines.slice(4,4+na).map(x=>({x:+x.slice(0,10),y:+x.slice(10,20),z:+x.slice(20,30),el:x.slice(31,34).trim()}));
const bonds=lines.slice(4+na,4+na+nb).map(x=>({a:+x.slice(0,3)-1,b:+x.slice(3,6)-1,o:+x.slice(6,9)}));
const mass={C:12.011,H:1.008,N:14.007,O:15.999,F:18.998403,S:32.06,P:30.973762,Cl:35.45};
let counts={};for(const a of atoms)counts[a.el]=(counts[a.el]||0)+1;
let q={heavy:na,bonds:nb,counts,heavy_mass:atoms.reduce((v,a)=>v+(mass[a.el]||0),0),mindeg:Math.min(...atoms.map((_,i)=>bonds.filter(b=>b.a===i||b.b===i).length))};
JSON.stringify({cif_info:info,nonpoly,cif_headers:keys.slice(0,45),pubchem_fields:fields,sdf_checks:q,seq_len:u.split('\n').slice(1).join('').length},null,2)