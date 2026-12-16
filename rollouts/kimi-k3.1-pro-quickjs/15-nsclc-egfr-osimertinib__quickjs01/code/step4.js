function vals(key){return raw.d2.split('\n').filter(l=>l.startsWith(key)).map(l=>l.slice(key.length).trim()).filter(Boolean)}
const out={};
for(const k of ['_entry.id','_struct.title','_struct_keywords.pdbx_keywords','_struct_keywords.text','_exptl.method','_refine.ls_d_res_high','_entity.pdbx_description','_entity.pdbx_mutation','_chem_comp.id','_chem_comp.name','_chem_comp.formula','_entity_poly.pdbx_seq_one_letter_code_can'])out[k]=vals(k);
JSON.stringify(out);