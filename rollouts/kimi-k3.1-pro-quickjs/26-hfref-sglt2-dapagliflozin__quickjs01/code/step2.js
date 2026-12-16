const s = raw.d1;
const keep = [];
for (const line of s.split("\n")) {
  if (/^(_struct\.|_entity\.|_entity_name_com\.|_pdbx_entity_nonpoly\.|_struct_keywords\.|_exptl\.|_citation\.|_chem_comp\.|_struct_ref\.|_struct_ref_seq\.|_pdbx_poly_seq_scheme\.|_entity_poly\.|_pdbx_struct_assembly\.)/.test(line) || /dapagliflozin|SGLT|SODIUM|SOLUTE CARRIER|glucose/i.test(line)) keep.push(line);
}
keep.slice(0,500).join("\n");