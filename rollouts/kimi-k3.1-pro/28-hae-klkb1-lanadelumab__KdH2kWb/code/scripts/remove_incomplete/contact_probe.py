import gemmi
s=gemmi.read_structure('/app/data/structures/4OGY.cif');s.setup_entities();s.remove_waters()
a=next(x for x in s[0]['A'] if x.seqid.num==578)['OG']
print(a.name,a.pos,a.occ,a.altloc,a.element,a.b_iso)
print([(x.name,x.seqid.num,x.entity_type,x.label_seq) for x in list(s[0]['A'])[:2]])
print([x for x in dir(s.entities[0]) if not x.startswith('_')])
for sub in s.entities[0].subchains():
 print('subchain',sub)
ns=gemmi.NeighborSearch(s[0],s.cell,5).populate()
for criterion in [('B',4.5),('\x00',4.5),('A',4.5)]:
 try:
  marks=ns.find_atoms(a.pos,criterion[0],radius=criterion[1]);print('mode',repr(criterion[0]),'n',len(marks))
  for m in list(marks)[:10]:
   print('mark',type(m),(m.x,m.y,m.z))
 except Exception as e:print(type(e).__name__,e)
for ch1 in s[0]:
 for ch2 in s[0]:
  print('contact method',ch1.name,ch2.name,ch1.calculate_contacts(ch2,5.0));raise SystemExit
