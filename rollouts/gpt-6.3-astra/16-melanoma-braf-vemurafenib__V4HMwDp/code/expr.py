import pandas as pd,numpy as np,gzip,csv
sets=['DUSP6 DUSP4 SPRY2 SPRY4 ETV4 ETV5 FOSL1','MKI67 PCNA MCM2 TOP2A CCNB1','ACTB GAPDH TBP RPLP0 PPIA']
for f,a in [('20051','571c'),('24862','6244'),('99898','10558')]:
 def read(file,start):
  with gzip.open(file+'.gz','rt',errors='replace') as h:
   for i,l in enumerate(h):
    if l.startswith('!Sample_title'):global names;names=next(csv.reader([l],delimiter='\t'))[1:]
    if l.startswith(start):break
  return pd.read_csv(file+'.gz',sep='\t',skiprows=i,comment='!',encoding_errors='replace',low_memory=False,quoting=3 if start=='ID\t' else 0,index_col=0)
 x=read(f,'"ID_REF');x.columns=names;x.index=x.index.astype(str);print(f,x.shape,np.nanpercentile(x,[5,50,95]))
 if f=='20051':x=np.log2(x+1)
 x=x-x.median();ann=read('p'+a,'ID\t')['Gene symbol'];ann.index=ann.index.astype(str);x=x.groupby(ann).median();print(x.shape)
 out={}
 for s in sets:
  z=x.loc[x.index.intersection(s.split())];print(z.index.tolist());out[s.split()[0]]=z.mean()
 t=pd.DataFrame(out);t.to_csv(f+'.csv');print(t.round(3) if f!='99898' else t[t.index.str.contains('vemurafenib')].round(3))
