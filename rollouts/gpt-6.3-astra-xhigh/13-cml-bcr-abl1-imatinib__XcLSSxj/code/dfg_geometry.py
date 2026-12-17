import gemmi
for pdb in ['2HYY','2GQG']:
 s=gemmi.read_structure('analysis/data/'+pdb+'.pdb'); print(pdb)
 for c in s[0]:
  rs={r.seqid.num:r for r in c}
  if 381 not in rs:continue
  for n in [381,382]:
   r=rs[n]
   try: chi=gemmi.calculate_dihedral(*[r.find_atom(a,'\x00').pos for a in ['N','CA','CB','CG']])
   except Exception:chi=None
   print(c.name,n,r.name,'chi1',chi)
  try:
   dca=rs[381].find_atom('CA','\x00').pos.dist(rs[382].find_atom('CA','\x00').pos)
   k=c[271].find_atom('NZ','\x00').pos
   print(c.name,'D381-F382 CA',dca,'F382-CD1 to K271-NZ',rs[382].find_atom('CD1','\x00').pos.dist(k),'D381-OD1 to K271-NZ',rs[381].find_atom('OD1','\x00').pos.dist(k),'D381-OD2 to K271-NZ',rs[381].find_atom('OD2','\x00').pos.dist(k))
  except Exception as e:print(e)
