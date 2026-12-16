const s=raw.d2;
const lines=s.split('\n');
const keep=lines.filter(x=>/(_entity|_chem_comp|_struct\.|nifed|NIF|DHP|amlod|verap|dilt|_pdbx_entity_nonpolymer)/i.test(x));
keep.slice(0,220).join('\n');