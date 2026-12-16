import gemmi, json, math
from pathlib import Path
base=Path('/app/analysis/data/structures')
for pdb in ['3OG7','4RZV']:
 st=gemmi.read_structure(str(base/f'{pdb}.cif'))
 print('\n',pdb,'models',len(st),'resolution',st.resolution)
 print('cell',st.cell.a,st.cell.b,st.cell.c,st.cell.alpha,st.cell.beta,st.cell.gamma,st.spacegroup_hm)
 for model in st:
  for chain in model:
   poly=[r for r in chain if r.entity_type==gemmi.EntityType.Polymer]
   lig=[r for r in chain if r.name=='032']
   print('chain',chain.name,'polymer_res',len(poly),'first',poly[0].seqid if poly else None,'last',poly[-1].seqid if poly else None,'ligands',len(lig))
   if poly:
    for seqid in [509,529,532,594,600,601]:
     rr=[r for r in poly if r.seqid.num==seqid]
     if rr: print(' residue',seqid,rr[0].name,rr[0].entity_type)
   for r in lig:
    print(' ligand',r.name,r.seqid,'atoms',len(r),'altlocs',sorted(set(a.altloc for a in r)))
 doc=gemmi.cif.read(str(base/f'{pdb}.cif'))
 b=doc.sole_block()
 for tag in ['_refine.ls_R_factor_R_work','_refine.ls_R_factor_R_free','_refine.ls_d_res_high','_refine.ls_number_reflns_obs','_refine.ls_percent_reflns_R_free','_refine.pdbx_overall_ESU_R','_refine.pdbx_overall_ESU_R_Free']:
  print(tag,b.find_value(tag))
 print('title',b.find_value('_struct.title'))
 print('exptl',b.find_value('_exptl.method'))
