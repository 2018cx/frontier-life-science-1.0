const cif=raw.d3;
const lines=cif.split(/\r?\n/);
const hits=lines.filter(x=>/(tafamidis|transthyretin|_chem_comp\.|_pdbx_entity_nonpoly|_entity\.|_struct_ref\.|_entity_poly\.|_struct_ref_seq\.)/i.test(x));
const groups={};
for(const key of ['_chem_comp.','_pdbx_entity_nonpoly.','_entity.','_entity_poly.','_struct_ref.','_struct_ref_seq.']) groups[key]=lines.filter(x=>x.startsWith(key)).slice(0,30);
({groups,hits:hits.filter(x=>!x.startsWith('_atom_site.')).slice(0,160).join('\n'),seq:raw.d1,lengths:{cif:cif.length}});