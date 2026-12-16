import json,sys,os
import numpy as np,pandas as pd
study=sys.argv[1]; pile_dir=sys.argv[2]; refpath=sys.argv[3]; out=sys.argv[4]
rows=json.load(open(f'ena/metadata/{study}_read_runs.json'))
ref=''.join(x.strip() for x in open(refpath) if not x.startswith('>')).upper()
agg=np.zeros((len(ref),4),dtype=np.int64)
controls=[]
for r in rows:
 if r['experiment_title'].startswith('Illumina MiSeq sequencing: Control'):
  p=pd.read_csv(os.path.join(pile_dir,r['run_accession']+'.pileup.tsv'),sep='\t')
  agg+=p[['A','C','G','T']].values.astype(np.int64);controls.append(r['run_accession'])
cons=list(ref);changed=[]
for i in range(len(ref)):
 if agg[i].sum()>=20:
  b='ACGT'[int(agg[i].argmax())]
  if b!=ref[i]:cons[i]=b;changed.append((i+1,ref[i],b,int(agg[i].sum()),float(agg[i].max()/agg[i].sum())))
open(out,'w').write('>control_consensus\n'+''.join(cons)+'\n')
json.dump({'controls':controls,'changed_positions':changed},open(out+'.json','w'),indent=2)
print('controls',len(controls),'changed',len(changed),'covered>=20',int((agg.sum(1)>=20).sum()),'of',len(ref))
print(changed[:20])
