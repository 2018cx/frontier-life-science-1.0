function parseSDF(text) {
  const lines = text.replace(/\r/g, "").split("\n");
  const na = parseInt(lines[3].slice(0, 3), 10);
  const nb = parseInt(lines[3].slice(3, 6), 10);
  const atoms = [];
  const element_counts = {};
  for (let i = 0; i < na; i++) {
    const s = lines[4 + i];
    const el = s.slice(31, 34).trim();
    atoms.push({element: el, x: +s.slice(0, 10), y: +s.slice(10, 20), z: +s.slice(20, 30)});
    element_counts[el] = (element_counts[el] || 0) + 1;
  }
  const bonds = [];
  const bond_counts = {};
  for (let i = 0; i < nb; i++) {
    const s = lines[4 + na + i];
    const type = +s.slice(6, 9);
    bonds.push([+s.slice(0, 3), +s.slice(3, 6), type]);
    bond_counts[type] = (bond_counts[type] || 0) + 1;
  }
  const props = {};
  for (let i = 4 + na + nb; i < lines.length; i++) {
    const m = lines[i].match(/^>\s*<([^>]+)>/);
    if (!m) continue;
    let value = [];
    for (i++; i < lines.length && lines[i] !== ""; i++) value.push(lines[i]);
    props[m[1]] = value.join("\n");
  }
  return {title: lines[0], atom_count_recorded: na, bond_count_recorded: nb,
    atoms, bonds, element_counts, bond_counts的美国: bond_counts, properties: props};
}
function hillFormula(counts) {
  const keys = Object.keys(counts).sort((a,b) => {
    const order = x => x === "C" ? 0 : x === "H" ? 1 : 2;
    return order(a) - order(b) || a.localeCompare(b);
  });
  return keys.map(k => k + (counts[k] === 1 ? "" : counts[k])).join("");
}
const a = parseSDF(raw.d1), b = parseSDF(raw.d2);
function summary(x) {
  const p = x.properties;
  const wanted = {};
  for (const k of Object.keys(p)) {
    if (/COMPOUND_CID|MOLECULAR_FORMULA|MOLECULAR_WEIGHT|EXACT_MASS|IUPAC_NAME|SMILES|INCHI|XLOGP|TOPOLOGICAL|HEAVY_ATOM|HYDROGEN_BOND|ROTATABLE|CHARGE|CACTVS/.test(k)) wanted[k] = p[k];
  }
  return {title: x.title, atoms: x.atom_count_recorded, bonds: x.bond_count_recorded,
    formula_from_elements: hillFormula(x.element_counts), element_counts: x.element_counts,
    bond_counts_by_numeric_type: x.bond_counts的美国,
    all_z_zero: x.atoms.every(v => v.z === 0), property_names: Object.keys(p), selected_properties: wanted};
}
JSON.stringify({baloxavir_marboxil_record: summary(a), baloxavir_record: summary(b),
  difference_marboxil_minus_baloxavir_elements: Object.fromEntries([...new Set([...Object.keys(a.element_counts), ...Object.keys(b.element_counts)])].map(k => [k, (a.element_counts[k] || 0) - (b.element_counts[k] || 0)]))}, null, 2);