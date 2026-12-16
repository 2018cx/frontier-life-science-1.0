(() => {
  const lines = raw.d1.split(/\r?\n/);
  const atoms = lines.filter(x => /^(ATOM|HETATM)\s/.test(x)).map(x => x.trim().split(/\s+/));
  const counts = {};
  for (const a of atoms) {
    const key = [a[0], a[5], a[17], a[18], a[16]].join("|");
    counts[key] = (counts[key] || 0) + 1;
  }
  const meta = lines.filter(x => /^(_struct\.|_exptl\.|_refine\.|_entity\.|_entity_poly\.|_struct_ref\.|_struct_ref_seq\.|_citation\.|_chem_comp\.|_pdbx_entity_nonpolymer\.)/.test(x));
  return {atoms: atoms.length, first: atoms.slice(0,4), counts, meta: meta.join("\n").slice(0,18000)};
})()