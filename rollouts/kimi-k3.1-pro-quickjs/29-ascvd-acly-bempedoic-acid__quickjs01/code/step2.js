const s=raw.d1;
const pick=(re)=>s.split('\n').filter(x=>re.test(x)).slice(0,80);
JSON.stringify({title:pick(/^_struct.title|^ _struct.title|_entity.pdbx_description|_exptl.method|_refine.ls_d_res_high|_em_3d_reconstruction.resolution/),ligands:pick(/^_chem_comp.id|^_chem_comp.name|^_pdbx_entity_nonpoly|_struct_site/)},null,2)