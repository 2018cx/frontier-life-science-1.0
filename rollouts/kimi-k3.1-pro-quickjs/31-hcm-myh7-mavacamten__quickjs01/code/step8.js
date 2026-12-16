function summary(cif){
 const a=cif.split(/\r?\n/), o={};
 o.size=a.length;
 o.title=(cif.match(/^_struct\.title\s+([^\n]+)/)||[])[1];
 o.method=(cif.match(/^_exptl\.method\s+([^\n]+)/)||[])[1];
 o.res=(cif.match(/^_refine\.ls_d_res_high\s+([^\n]+)/)||[])[1];
 o.descriptions=[...cif.matchAll(/^_entity\.pdbx_description\s+([^\n]+)/g)].map(m=>m[1]);
 o.names=[...new Set((cif.match(/^_struct_keywords\.text\s+([^\n]+)/)||[]).slice(1))];
 o.keywords=(cif.match(/^_struct_keywords\.text\s+([^\n]+)/)||[])[1];
 o.entities=a.filter(x=>/^1\s+(polymer|non-polymer|water)/.test(x)).slice(0,20);
 o.chemcomp=[...new Set(a.filter(x=>/^(ATOM|HETATM)/.test(x)).map(x=>x.split(/\s+/)[5]))];
 o.chainres={};
 for(const l of a){
  if(/^(ATOM|HETATM)/.test(l)){
   const p=l.split(/\s+/), key=p[5]+":"+p[17];
   o.chainres[key]=o.chainres[key]||new Set(); o.chainres[key].add(p[8]+"/"+p[9]);
  }
 }
 o.chainres=Object.fromEntries(Object.entries(o.chainres).map(([k,v])=>[k,v.size]));
 o.ligandRows=a.filter(x=>/^(MAV|6C8|CK\w|MYK|MVA)\s/.test(x)).slice(0,30);
 return o;
}
JSON.stringify({d7:summary(raw.d7),sdf:raw.d1.split("\n").slice(0,5)},null,2)