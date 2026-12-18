import gzip,pandas as pd
wanted=['CACNA1C','CACNA1D','CACNA1S','ACTA2','MYH11','KCNMA1','KCNA5']
rows=[]
with gzip.open('analysis/data/gtex_median_tpm.gct.gz','rt') as f:
 next(f);next(f);head=next(f).rstrip().split('\t')
 for line in f:
  a=line.rstrip().split('\t')
  if a[1] in wanted:
   rows.append(a)
d=pd.DataFrame(rows,columns=['Ensembl','Name']+head[2:]);d.to_csv('analysis/outputs/gtex_median_TPM.tsv',sep='\t',index=False)
sel=['Artery - Aorta','Artery - Coronary','Artery - Tibial','Heart - Left Ventricle','Heart - Atrial Appendage','Muscle - Skeletal','Liver','Whole Blood','Brain - Cerebellum']
for i,r in d.iterrows():print(r['Name'],r.Ensembl,[(x,float(r[x])) for x in sel])
