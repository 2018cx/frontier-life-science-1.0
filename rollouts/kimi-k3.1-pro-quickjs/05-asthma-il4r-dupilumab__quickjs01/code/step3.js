const lines=raw.d1.split('\n');
({
 header:lines.slice(0,260).join('\n'),
 atom_example:lines.filter(x=>x.startsWith('ATOM')).slice(0,2),
 sequence_blocks:lines.filter(x=>x.startsWith('_entity_poly')||x.startsWith('_struct_ref')||x.startsWith('_struct_asym')||x.startsWith('_entity.')).slice(0,100)
});