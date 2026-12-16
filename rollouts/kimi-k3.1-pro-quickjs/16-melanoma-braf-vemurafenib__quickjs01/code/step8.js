(() => {
  const L=raw.d1.split(/\r?\n/), H=L.filter(x=>x.startsWith("HETATM ")).map(x=>x.trim().split(/\s+/));
  const comp=L.filter(x=>x.startsWith("_chem_comp."));
  const idx=comp.findIndex(x=>x==="_chem_comp.id ");
  const getMeta=()=>{
    const out={};
    for(let i=0;i<L.length;i++){
      if(L[i].startsWith("_chem_comp.id")) { }
    }
    const start=L.findIndex(x=>x.startsWith("_chem_comp.id"));
    return {start, block:L.slice(start,start+35)};
  };
  const fields={record:0,id:1,g2:2,g3:3,g4:4,res:5,entity:6,chain:7,seq:8,coordx:10,coordy:11,coordz:12,occ:13,b:14,authSeq:16,authRes:17,authChain:18};
  const lig=H.filter(a=>a[5]==="C01"||a[5]==="C10");
  const uniq={}; for(const a of H){const k=[a[5],a[7],a[8],a[17],a[18]].join("|");(uniq[k]??=[]).push(a[2]);}
  const ligGroups={};for(const a of H){(ligGroups[a[18]+"|"+a[16]]??=[]).push(a)}
  const prot=L.filter(x=>x.startsWith("ATOM ")).map(x=>x.trim().split(/\s+/));
  const out={};
  for(const [g,ls] of Object.entries(ligGroups)){
    const cs=[];for(const a of prot)for(const b of ls){const d=Math.hypot(+a[10]-+b[10],+a[11]-+b[11],+a[12]-+b[12]);if(d<=4.5)cs.push({res:a[5]+" "+a[8],atom:a[2],lig:b[2],d:+d.toFixed(2)})}
    cs.sort((a,b)=>a.d-b.d);const by={};for(const c of cs)by[c.res]=Math.min(by[c.res]??99,c.d);
    out[g]={n:ls.length,formula:ls.map(x=>x[2]).join(","),contacts:by,closest:cs.slice(0,8)};
  }
  return {het_groups:uniq, chem_meta:getMeta(), analyses:out};
})()