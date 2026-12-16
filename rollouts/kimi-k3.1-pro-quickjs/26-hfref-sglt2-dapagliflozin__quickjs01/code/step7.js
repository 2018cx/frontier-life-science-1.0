const s=raw.d3;
const out=s.split("\n").filter(x=>/^(_struct\.|_entity\.|_pdbx_entity_nonpoly\.|_chem_comp\.|_exptl\.|_refine\.|_struct_keywords\.|_citation\.title|_pdbx_audit_revision_history)/.test(x)||/dapagliflozin|SGLT|SODIUM|SOLUTE CARRIER/i.test(x));
out.slice(0,300).join("\n");