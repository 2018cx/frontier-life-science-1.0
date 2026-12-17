import gemmi, numpy as np
for p in ['2HYY','1IEP','2GQG']:
 s=gemmi.read_structure('analysis/data/'+p+'.pdb'); print(p)
 for c in s[0]:
  rs={r.seqid.num:r for r in c}; ligs=[r for r in c if r.name in ('STI','1N1')]
  for l in ligs:
   d=[]
   for r in c:
    if r.seqid.num<220 or r==l:continue
    ra=[a for a in r if a.element.name not in ('H','D')];la=[a for a in l if a.element.name not in ('H','D')]
    if ra and la:
     x=min(a.pos.dist(b.pos) for a in la for b in ra)
     if x<4:d.append((r.seqid.num,r.name,round(x,2)))
   print(c.name,l.name,l.seqid.num,'contacts<4A',d)
