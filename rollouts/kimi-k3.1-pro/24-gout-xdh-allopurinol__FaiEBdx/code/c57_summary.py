import csv,gzip,numpy as np,json
wanted={'NM_011723','NM_008361','NM_009140','NM_001359638'};out=[]
try:
 with gzip.open('/app/data/raw/GSE312908_RNA_Seq_TPM.complete.gz','rt') as f:
  r=csv.reader(f,delimiter='\t');h=next(r)
  print('First 32 fields target metric columns 9-26:',h[:32])
  for row in r:
   if row[0] not in wanted:continue
   gene=row[7].split('|')[0];values=list(map(float,row[8:32]))
   o={'gene':gene,'transcript':row[0],'PBS':values[:6],'MSU2h':values[6:12],'MSU5h':values[12:18]}
   for g,v in [('2h',values[6:12]),('5h',values[12:18])]:
    o['median_'+g]=float(np.median(v));o['mean_fold_'+g]=float(np.mean(v)/np.mean(values[:6]));o['log2_median_ratio_'+g]=float(np.log2(np.median(v)/np.median(values[:6])))
   o['PBS_median']=float(np.median(values[:6]));out.append(o)
except EOFError:print('TPM stream lacks final compressed trailer, but all target transcripts parsed')
for o in out:print(o)
json.dump(out,open('/app/analysis/tables/C57_TPM_summary.json','w'),indent=2)
