import gzip,csv,numpy as np,json
out=[];nread=0
try:
 with gzip.open('/app/data/raw/GSE312908_RNA_Seq_TPM.complete.gz','rt') as f:
  r=csv.reader(f,delimiter='\t');h=next(r)
  for row in r:
   nread+=1
   if row[8].split('|')[0] not in ['Cxcl2','Il1b','Xdh','Nlrp3'] :continue
   selects={'PBS':['s1PBS'],'MSUc2h':['s1MSUc2h'],'MSUc5h':['s1MSUc5h']}
   record={'transcript':row[0],'gene':row[8].split('|')[0]}
   for g,names in selects.items():
    ix=[i for i in range(8,len(h)) if h[i] in names];v=[float(row[i]) for i in ix]
    record[g]={'n':len(v),'values':v,'median':float(np.median(v)),'range':[min(v),max(v)]}
   out.append(record)
except EOFError:print('Read',nread,'transcripts before trailer error; targets all retained')
for r in out:
 print(r['gene'],r['transcript'])
 for group in ['PBS','MSUc2h','MSUc5h']:
  r[group]['log2_vs_pbs']=float('nan')
  print(group,r[group])
print('header first 24',h[:24])
json.dump({'nread':nread,'data':out},open('/app/analysis/tables/GSE312908_TPM_replicates.json','w'),indent=2)
