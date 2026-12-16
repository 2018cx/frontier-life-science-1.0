import json,re
from Bio.PDB import PDBParser
import numpy as np
A=json.load(open('/app/analysis/results/struct_align.json'))
P=PDBParser(QUIET=True)
def contacts(pdb,resn,rn):
 s=P.get_structure('x',pdb)[0]['A'];rr=[r for r in s if r.id[1]==rn and r.resname==resn][0];lig=np.array([a.coord for a in rr if a.element!='H']);o={}
 for r in s:
  if r.id[0]!=' ':continue
  x=np.array([a.coord for a in r if a.element!='H']);
  if len(x) and np.min(np.linalg.norm(x[:,None,:]-lig[None,:,:],axis=2))<4.5:o[(r.resname,r.id[1])]=None
 return o
out={}
for key,pdb,rn in [('AAK1_JAK2','/app/analysis/data/6WTO.pdb',1203),('AAK1_BMP2K','/app/analysis/data/4W9X.pdb',403)]:
 mp={(re.match(r'[A-Z]+',b).group(),int(re.search(r'\d+',b).group())) : (re.match(r'[A-Z]+',a).group(),int(re.search(r'\d+',a).group())) for a,b,d in A[key]['mapping']}
 cc=contacts(pdb,'3JW',rn);conv=[];missing=[]
 for (aa,bb) in cc:
  if (aa,bb) in mp:
   a,ai=mp[(aa,bb)];conv.append({'source':f'{aa}{bb}','AAK1':f'{a}{ai}','identical':aa==a})
  else:missing.append(f'{aa}{bb}')
 out[key]={'source_contact_residues':len(cc),'mapped_to_AAK1':conv,'mapped_count':len(conv),'identical_count':sum(x['identical'] for x in conv),'unmapped':missing}
print(json.dumps(out,indent=2));open('/app/analysis/results/contact_mapping.json','w').write(json.dumps(out,indent=2))
