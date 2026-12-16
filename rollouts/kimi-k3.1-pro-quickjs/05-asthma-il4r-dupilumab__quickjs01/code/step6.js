const L=raw.d5.split('\n');
({
  meta:L.filter(x=>/^_struct\.title|^_exptl\.method|^_refine\.ls_d_res_high|^_entity\./.test(x)).slice(0,30),
  around_entities:L.slice(L.findIndex(x=>x==='_entity.id '),L.findIndex(x=>x==='_entity.id ')+55).join('\n'),
  uniprot:raw.d4,
  save:{note:'PDB identifiers are tested directly against deposited metadata; rejected records are documented.'}
});