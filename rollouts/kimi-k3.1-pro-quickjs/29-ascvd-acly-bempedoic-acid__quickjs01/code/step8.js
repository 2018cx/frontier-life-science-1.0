const out={};
for(const id of ['d1','d7']){
 const L=raw[id].split('\n');
 const take=(key,n)=>{const i=L.findIndex(x=>x.startsWith(key));return i<0?null:L.slice(i,i+n).join('\n')};
 out[id]={title:take('_struct.title',3),method:take('_exptl.method',2),resolution:take('_refine.ls_d_res_high',2),nonpoly:take('_pdbx_entity_nonpoly.entity_id',25),sites:take('_struct_site.id',50)};
 out[id].het=[...new Set(L.filter(x=>/^HETATM/.test(x)).map(x=>x.trim().split(/\s+/).slice(3,8).join(' ')))].slice(0,100);
}
const sdf=raw.d6.split('\n'), counts=sdf[3].trim().split(/\s+/).map(Number), na=counts[0];
let atoms=[];for(let i=4;i<4+na;i++){const p=sdf[i].trim().split(/\s+/);atoms.push({x:+p[0],y:+p[1],z:+p[2],el:p[3],chargeCode:+p[5]})}
let formula={};atoms.forEach(a=>formula[a.el]=(formula[a.el]||0)+1);
const implicitH=C=>4*C-2*(atoms.filter(a=>a.el==='C').length?0:0); // not used: explicit formula comes from valence/bond calculation below
let bonds=[];for(let i=4+na;i<4+na+counts[1];i++){const p=sdf[i].trim().split(/\s+/).map(Number);bonds.push(p)}
let val=Array(na).fill(0);bonds.forEach(b=>{val[b[0]-1]+=b[2];val[b[1]-1]+=b[2]});
atoms.forEach((a,i)=>{if(a.el==='C')formula.H=(formula.H||0)+Math.max(0,4-val[i]);if(a.el==='N')formula.H=(formula.H||0)+Math.max(0,3-val[i])});
out.bempedoic_acid={pubchemCID:sdf[0],atoms:na,bonds:counts[1],formula,halo:f=>f,heavyAtomCounts:formula,atomsXYZ:atoms.slice(0,8),has3D:atoms.some(a=>a.z!==0),netFormalCharge:atoms.reduce((z,a)=>z+(a.chargeCode===1?3:a.chargeCode===2?2:a.chargeCode===3?1:a.chargeCode===5?-1:a.chargeCode===6?-2:a.chargeCode===7?-3:0),0)};
delete out.bempedoic_acid.halo;
const seq=raw.d5.split('\n').slice(1).join('');out.uniprot={accession:raw.d5.split('\n')[0],sequenceLength:seq.length,c(seq){return seq.indexOf(seq)}};
delete out.uniprot.c;
JSON.stringify(out,null,2)