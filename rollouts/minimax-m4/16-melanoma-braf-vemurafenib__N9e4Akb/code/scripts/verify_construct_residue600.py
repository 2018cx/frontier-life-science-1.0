import gemmi
for pdb in ['3OG7','4RZV']:
 st=gemmi.read_structure(f'/app/analysis/data/structures/{pdb}.cif')
 ent=[e for e in st.entities if e.entity_type==gemmi.EntityType.Polymer][0]
 print(pdb)
 for ch in st[0]:
  nums=[r.seqid.num for r in ch if r.entity_type==gemmi.EntityType.Polymer]
  r600=[r for r in ch if r.entity_type==gemmi.EntityType.Polymer and r.seqid.num==600]
  print(' chain',ch.name,'residue600_coordinate',[(r.name,r.label_seq,ent.full_sequence[r.label_seq-1]) for r in r600],
        'missing_597_614',[i for i in range(597,615) if i not in nums])
