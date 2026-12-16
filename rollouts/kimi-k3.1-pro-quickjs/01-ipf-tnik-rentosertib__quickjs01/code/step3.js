const c = raw.d2;
const pick = (prefix, n=8) => c.split('\n').filter(l => l.startsWith(prefix)).slice(0,n).join('\n');
const hits = c.split('\n').filter(l => /TNIK|TRAF2|NCK|isoquinoline|5-fluoro|ATP|adenosine|inhibitor/i.test(l)).slice(0,40).join('\n');
const seq = pick('_entity_poly.pdbx_seq_one_letter_code', 2);
const cifAtoms = c.split('\n').filter(l => /^HETATM/.test(l)).length;
({bytes:c.length, hits, seq, HETATM_lines:cifAtoms, drug: raw.d1.split('\n').slice(0,6)})