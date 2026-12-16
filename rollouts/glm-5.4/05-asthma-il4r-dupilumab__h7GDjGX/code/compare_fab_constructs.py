import gemmi,pandas as pd,numpy as np,json
AA3to1={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
def residues(p,chain):
 b=gemmi.cif.read(f'/app/analysis/{p}.cif').sole_block();d={}
 for r in b.find('_atom_site.',['label_comp_id','auth_asym_id','auth_seq_id','label_atom_id']):
  if r[1]==chain and r[3]=='CA' and r[0] in AA3to1:d[int(r[2])]=AA3to1[r[0]]
 return d
out={}
for role,a,b in [('heavy','A','A'),('light','B','B')]:
 x=residues('6WGL',a);y=residues('6WGB',b);common=sorted(set(x)&set(y));diff=[(i,x[i],y[i]) for i in common if x[i]!=y[i]]
 # variable domain is approximately residues 1-108 light, 1-113 heavy; compare full and N-terminal 120 as conservative construct assessment
 out[role]={'common_CA':len(common),'only_6WGL':len(set(x)-set(y)),'only_6WGB':len(set(y)-set(x)),'differences':diff,'differences_first120':[d for d in diff if d[0]<=120]}
print(json.dumps(out,indent=2));open('/app/analysis/fab_construct_comparison.json','w').write(json.dumps(out,indent=2))
