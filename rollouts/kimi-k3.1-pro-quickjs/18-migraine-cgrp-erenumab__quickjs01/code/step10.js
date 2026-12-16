const out={};
for(const id of ['d7','d9']){
 const s=raw[id], L=s.split(/\r?\n/);
 function block(tag,n){const i=L.findIndex(x=>x.startsWith(tag));return i<0?'NOT FOUND':L.slice(i,i+n).join('\n');}
 out[id]={title:block('_struct.title',8),method:block('_exptl.',12),refine:block('_refine.',25),em:block('_em_3d_reconstruction.',20),entity:block('_entity.id ',45),poly:block('_entity_poly.entity_id',20),chains:block('_struct_asym.id',30),software:block('_software.',20),citation:block('_citation.',20)};
}
JSON.stringify(out,null,2).slice(0,30000)