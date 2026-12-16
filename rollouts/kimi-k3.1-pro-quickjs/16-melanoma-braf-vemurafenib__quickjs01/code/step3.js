const lines = raw.d1.split(/\r?\n/);
const atomLines = lines.filter(x => /^(ATOM|HETATM)\s/.test(x)).map(x => x.trim().split(/\s+/));
const ligandCounts = {};
for (const a of atomLines) {
  if (a[3] !== "HOH") {
    const key = [a[0], a[3], a[5], a[4], a[6]].join("|");
    ligandCounts[key] = (ligandCounts[key] || 0) + 1;
  }
}
const entityBlocks = [];
for (let i = 0; i < lines.length; i++) {
  if (lines[i].startsWith("_entity.") || lines[i].startsWith("_entity_poly.") || lines[i].startsWith("_struct_ref.") || lines[i].startsWith("_pdbx_entity_nonpolymer.") || lines[i].startsWith("_chem_comp.")) entityBlocks.push(lines[i]);
}
return JSON.stringify({atoms:atomLines.length, first:atomLines.slice(0,3), ligands:ligandCounts, entity:entityBlocks.join("\n").slice(0,12000)}, null, 2);