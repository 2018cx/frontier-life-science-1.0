from fetch import *
import json,collections,re
ids=[x['id'] for x in json.load(open('ctss'))['uniProtKBCrossReferences'] if x['database']=='PDB'];os.makedirs('pdb',exist_ok=True)
batch({'pdb/'+k+'.pdb':f'https://files.rcsb.org/download/{k}.pdb' for k in ids if not os.path.exists('pdb/'+k+'.pdb')})
for k in ids:
 f='pdb/'+k+'.pdb'
 if not os.path.exists(f):continue
 p=open(f).readlines();lig=collections.defaultdict(list)
 for l in p:
  if l.startswith('HETATM') and l[16] in ' A' and l[17:20]!='HOH' and l[76:78].strip()!='H':lig[l[17:27]].append(l[76:78].strip())
 print(k,';'.join(sorted(set(a[:3]+':'+''.join(sorted(b)) for a,b in lig.items()))), 'MATCH' if any(sorted(b)==sorted('CCCCCCCCFFFNNOS') for b in lig.values()) else '-')
