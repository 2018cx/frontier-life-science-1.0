from Bio.PDB import MMCIFParser
s=MMCIFParser(QUIET=True).get_structure('x','/app/analysis/5YLV.cif')[0]
A=[r for r in s['A'] if r.id[0]==' ']; B=[r for r in s['B'] if r.id[0]==' ']
pairs=[]
for ra in A:
 for rb in B:
  d=min(a-b for a in ra for b in rb)
  if d<4.5:pairs.append((d,ra.id[1],ra.resname,rb.id[1],rb.resname))
print('interchain residue pairs <4.5A',len(pairs))
for x in sorted(pairs)[:15]:print('%.2f A-A%s %s B-%s %s'%x)
