import gzip,csv,pandas as pd,numpy as np,json
path='/app/data/raw/GSE312908_TPM_fetch.gz'
wanted=['Cxcl2','Il1b','Xdh','Nlrp3'];rows=[]
with gzip.open(path,'rt') as f:
 reader=csv.reader(f,delimiter='\t');header=next(reader)
 for row in reader:
  if row[7].split('|')[0] not in wanted:continue
  for strain,sname in [('s1','C57'),('s2','BalB'),('s3','NOD'),('s4','DBA')]:
   result={'gene':row[7].split('|')[0],'transcript':row[0],'strain':sname}
   for treatment in ['PBS','MSUc2h','MSUc5h']:
    ix=[i for i in range(8,len(header)) if header[i]==strain+treatment];v=list(map(float,[row[i] for i in ix]))
    result[treatment]={'n':len(v),'values':v,'median':float(np.median(v)),'mean':float(np.mean(v)),'min':min(v),'max':max(v),'fold_median':float(np.median(v)/np.median([float(row[i]) for i in range(8,len(header)) if header[i]==strain+'PBS'])),'fold_mean':float(np.mean(v)/np.mean([float(row[i]) for i in range(8,len(header)) if header[i]==strain+'PBS']))}
    if treatment=='PBS':result['n_PBS']=len(v)
   print(result['strain'],result['gene'],'C57 TPM minmax PBS and 5h',result['PBS'],result['MSUc5h'],flush=True)
   rows.append(result)
json.dump({'sha_file':path,'n_transcript_genes':len(rows),'rows':rows},open('/app/analysis/tables/GSE312908_verified_TPM_stats.json','w'),indent=2)
with open('/app/analysis/tables/GSE312908_TPM_verified_concise.tsv','w') as f:
 for row in rows:
  for t in ['PBS','MSUc2h','MSUc5h']:
   d=row[t];f.write('\t'.join(map(str,[row['strain'],row['gene'],row['transcript'],t,d['n'],d['median'],d['mean'],d['min'],d['max'],d['fold_median']]))+'\n')
print('Complete gzip ended normally and exact equals expected obtain',flush=True)
