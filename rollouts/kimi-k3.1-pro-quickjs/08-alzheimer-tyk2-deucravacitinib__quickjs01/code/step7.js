const L=raw.d1.split(/\r?\n/), S=raw.d4.split(/\r?\n/), U=raw.d5.split("\n").slice(1).join("");
const hi=L.findIndex(x=>x.trim()==="_atom_site.group_PDB");let hs=[];for(let i=hi;i<L.length&&L[i].startsWith("_atom_site.");i++)hs.push(L[i].trim());
const A=[];for(let i=hi+hs.length;i<L.length;i++){if(!/^(ATOM|HETATM) /.test(L[i]))break;let p=L[i].split(/\s+/),o={};hs.forEach((h,j)=>o[h.replace("_atom_site.","")]=p[j]);A.push(o)}
function wl(nodes,edges){let adj=nodes.map(()=>[]);edges.forEach(([i,j])=>{adj[i].push(j);adj[j].push(i)});let lab=nodes.map(x=>x.e);for(let k=0;k<4;k++)lab=lab.map((x,i)=>x+"["+adj[i].map(j=>lab[j]).sort().join(",")+"]");return lab.sort()}
const n=+S[3].slice(0,3),nb=+S[3].slice(3,6);let sn=[],se=[];for(let i=0;i<n;i++){let e=S[i+4].slice(31,34).trim();sn.push({e,x:+S[i+4].slice(0,10),y:+S[i+4].slice(10,20)})}for(let i=0;i<nb;i++){let l=S[4+n+i],a=+l.slice(0,3)-1,b=+l.slice(3,6)-1;if(sn[a].e!=="H"&&sn[b].e!=="H")se.push([a,b])}let sh=sn.map((x,i)=>({...x,i})).filter(x=>x.e!=="H"), remap={};sh.forEach((x,i)=>remap[x.i]=i);se=se.map(([a,b])=>[remap[a],remap[b]]);let swl=wl(sh,se);
let results={sdfHeavy:sh.length,sdfBondsHeavy:se.length};results.models=[];
for(const ch of [...new Set(A.filter(a=>a.label_comp_id==="LB7").map(a=>a.label_asym_id))]){
 const la=A.filter(a=>a.label_comp_id==="LB7"&&a.label_asym_id===ch&&a.type_symbol!=="H");
 const ed=[];for(let i=0;i<la.length;i++)for(let j=i+1;j<la.length;j++){const d=Math.hypot(+la[i].Cartn_x-+la[j].Cartn_x,+la[i].Cartn_y-+la[j].Cartn_y,+la[i].Cartn_z-+la[j].Cartn_z);if(d<=1.85)ed.push([i,j])}
 const cwl=wl(la.map(a=>({e:a.type_symbol})),ed);let common=0,used=new Set(cwl.map((_,i)=>i));for(const x of swl){const j=cwl.findIndex((y,i)=>used.has(i)&&y===x);if(j>=0){common++;used.delete(j)}}results.models.push({chain:ch,n:la.length,inferredBonds:ed.length,WL4LabelsIdentical:common===swl.length,sharedLabels:common,total:swl.length});
 const pa=A.filter(a=>a.group_PDB==="ATOM"&&a.auth_asym_id==="A");let binds={};for(const a of la)for(const p of pa){let d=Math.hypot(+a.Cartn_x-+p.Cartn_x,+a.Cartn_y-+p.Cartn_y,+a.Cartn_z-+p.Cartn_z);if(d<=4){let k=+p.auth_seq_id+":"+p.auth_res_id;binds[k]=Math.min(binds[k]??99,d)}}results["contacts_"+ch]=Object.entries(binds).sort((a,b)=>a[1]-b[1]).slice(0,20).map(([res,d])=>[res,+d.toFixed(2)]);
}
const observed=[...new Set(A.filter(a=>a.group_PDB==="ATOM").map(a=>a.auth_seq_id+":"+a.auth_res_id))];results.uniProt={length:U.length,construct:observed[0]+"..."+observed[observed.length-1],fragmentFirst:U.slice(570,610),fragmentAtKD:N(U)};
function N(x){return x.slice(979,1004)}
results;