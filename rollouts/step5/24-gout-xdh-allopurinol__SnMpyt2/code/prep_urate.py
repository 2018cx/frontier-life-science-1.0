import pandas as pd,json,numpy as np
path='/app/analysis/raw_gwas/GCST90319906.tsv.gz'
chunks=[]; xdh=[]; total=0; bad=0
for chunk in pd.read_csv(path,sep='\t',chunksize=500000,dtype={'chromosome':'int8','base_pair_location':'int32','effect_allele':'category','other_allele':'category','variant_id':'string'}):
 total+=len(chunk)
 p=pd.to_numeric(chunk['p_value'],errors='coerce')
 mask=(p<1e-5)
 if mask.any(): chunks.append(chunk.loc[mask].copy())
 maskx=(chunk.chromosome==2)&(chunk.base_pair_location>=31450000)&(chunk.base_pair_location<=31750000)
 if maskx.any(): xdh.append(chunk.loc[maskx].copy())
 bad+=int(p.isna().sum())
out=pd.concat(chunks,ignore_index=True)
out.to_csv('/app/analysis/urate_p_lt_1e-5.tsv',sep='\t',index=False)
xd=pd.concat(xdh,ignore_index=True); xd.to_csv('/app/analysis/urate_XDH_region.tsv',sep='\t',index=False)
summary={'input_file':path,'rows_read':total,'missing_p':bad,'rows_p_lt_1e-5':len(out),'rows_p_lt_5e_8':int((pd.to_numeric(out.p_value)<5e-8).sum()),'xdh_region_rows':len(xd)}
if len(xd):
 xd=xd.assign(pnum=pd.to_numeric(xd.p_value,errors='coerce')).sort_values('pnum')
 summary['xdh_region_min_p']=float(xd.pnum.min()); summary['xdh_region_lead']=xd.iloc[0][['chromosome','base_pair_location','effect_allele','other_allele','beta','standard_error','p_value','variant_id']].to_dict()
json.dump(summary,open('/app/analysis/urate_prep_summary.json','w'),indent=2,default=str)
print(json.dumps(summary,indent=2,default=str))
print('TOP XDH')
print(xd.head(20).to_string(index=False))
