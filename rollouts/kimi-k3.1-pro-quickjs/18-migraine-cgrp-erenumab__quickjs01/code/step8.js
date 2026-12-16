const s=raw.d7;
const lines=s.split(/\r?\n/);
function blocks(tag,n=40){const i=lines.findIndex(x=>x.startsWith(tag)); return i<0?'NOT FOUND':lines.slice(i,i+n).join('\n');}
JSON.stringify({entry:blocks('data_',5),struct:blocks('_struct.',25),entityName:blocks('_entity.',30),poly:blocks('_entity_poly.',35),chem:blocks('_chem_comp.',20),assembly:blocks('_pdbx_struct_assembly.',20),entitySrc:blocks('_entity_src_gen.',20)},null,2).slice(0,18000)