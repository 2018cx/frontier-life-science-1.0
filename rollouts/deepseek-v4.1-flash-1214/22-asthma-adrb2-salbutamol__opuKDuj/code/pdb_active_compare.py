from Bio.PDB import MMCIFParser,Superimposer
import numpy as np,json
p=MMCIFParser(QUIET=True)
a=next(iter(p.get_structure('7DHI','/app/data/7DHI.cif')))['R']
b=next(iter(p.get_structure('2RH1','/app/data/2RH1.cif')))['A']
ca=lambda ch,n: ch[n]['CA'] if n in ch and 'CA' in ch[n] else None
segments=[(30,60),(67,96),(106,139),(149,171),(197,225),(305,328)]
fixed=[]; moving=[]; labels=[]
for lo,hi in segments:
 for n in range(lo,hi+1):
  x=ca(a,n); y=ca(b,n)
  if x and y: fixed.append(x); moving.append(y); labels.append(n)
sup=Superimposer(); sup.set_atoms(fixed,moving)
rot,tran=sup.rotran
for atom in b.get_atoms(): atom.coord=np.dot(atom.coord,rot)+tran
core_rms=np.sqrt(np.mean([np.sum((x.coord-y.coord)**2) for x,y in zip(fixed,moving)]))
tm6=[]
for n in range(267,299):
 x=ca(a,n); y=ca(b,n)
 if x and y: tm6.append((n,float(np.linalg.norm(x.coord-y.coord))))
out={'aligned_core_n':len(fixed),'core_ca_rmsd_A':float(core_rms),'tm6_n':len(tm6),'tm6_mean_displacement_A':float(np.mean([d for _,d in tm6])),'tm6_max_displacement_A':float(max(d for _,d in tm6)),'tm6_residue_at_max':max(tm6,key=lambda x:x[1])[0],'tm6_values':tm6}
print(json.dumps({k:v for k,v in out.items() if k!='tm6_values'},indent=2))
print('tm6 sample',tm6)
open('/app/data/pdb_active_compare.json','w').write(json.dumps(out,indent=2))
