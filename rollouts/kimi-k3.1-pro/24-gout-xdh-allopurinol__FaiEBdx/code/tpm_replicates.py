import gzip,csv,numpy as np,json
p='/app/data/raw/GSE312908_RNA_Seq_TPM.complete.gz'
wanted=['Cxcl2','Il1b','Xdh','Nlrp3'];res=[];count=0
try:
 with gzip.open(p,'rt') as f:
  r=csv.reader(f,delimiter='\t');h=next(r)
  for row in r:
   count+=1
   if row[8].split('|')[0] not in wanted:continue
   inds={'PBS':[i for i in range(8,len(h)) if h[i]=='s1PBS'],'MSUc2h':[i for i in range(8,len(h)) if h[i]=='s1MSUc2h'],'MSUc5h':[i for i in range(8,len(h)) if h[i]=='s1MSUc5h']}
   o={'gene':row[8].split('|')[0],'transcript':row[0]}
   for group in inds:
    v=[float(row[i]) for i in inds[group]];o[group]={'n':len(v),'values':v,'median':float(np.median(v)),'range':[min(v),max(v)]}
   res.append(o)
   print(o,flush=True)
except EOFError as e:print('Got',count,'rows; compressed trailer missing; targeted subset complete if rows found',e)
json.dump({'rows_before_eof':count,'data':res},open('/app/analysis/tables/GSE312908_TPM_replicates.json','w'),indent=2)
