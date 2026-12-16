const lines = raw.d2.split('\n');
const keep = lines.filter(l => /(_struct\.|_entity(_poly)?\.|_pdbx_entity_nonpoly|_chem_comp\.|_exptl\.|_refine\.|_struct_keywords|_citation\.)/.test(l));
keep.slice(0,240).join('\n');