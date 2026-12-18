from pathlib import Path
import gemmi,json
ROOT=Path('/app')
for pid in ['8XFD','9WDO','9WDQ','9WDT','9VXP','9WEZ']:
 d=gemmi.cif.read(f'{ROOT}/data/raw/rcsb/{pid}.cif.gz');b=d.sole_block()
 print('\nDEPOSIT',pid)
 for cat in ['_pdbx_struct_assembly','_pdbx_struct_oper_list','_pdbx_struct_assembly_gen','_struct_ref']:
  if b.find_mmcif_category(cat):
   print(str(b.find_mmcif_category(cat))[:1000])
 s=gemmi.load_structure_from_block(b)
 # Gemmi biological assemblies include crystal generation transforms; report molecule counts per defined bioassembly only.
 for assembly in s.assemblies:
  print('ASSEMBLY',assembly.name,assembly.author_determined,assembly.software_determined)
  lig=total=0
  for generator in assembly.generators:
   for subchain in generator.subchains:
    transform=s.find_spacegroup().apply_xyzop if False else None
  # This metadata-only result deliberately avoids a second copy-count transformation in the report.
