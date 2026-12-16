import sys,json,pandas as pd
sys.path.insert(0,'/app/analysis/scripts');import net
sys.path.insert(0,'/tmp/xena2');import xenaPython.xenaQuery as xq
m=pd.read_csv('/app/analysis/raw/model_list_latest.csv',dtype=str)
b=m[(m.tissue=='Breast') & (m.cancer_type.str.contains('Breast',na=False))]
out=[]
for ds in ['ccle/CCLE_DepMap_18Q2_RNAseq_RPKM_20180502','ccle/CCLE_DepMap_18Q2_RNAseq_reads_20180502.log2']:
 h='https://ucscpublic.xenahubs.net';all_s=set(xq.dataset_samples(h,ds));use=[s for s in b.CCLE_ID.dropna() if s in all_s]
 z=xq.dataset_gene_values(h,ds,use,['ERBB2'])[0]['scores'][0]
 print(ds,len(use),sum(v is not None for v in z))
 out.append(pd.DataFrame({'CCLE_ID':use,ds:z}))
r=out[0].merge(out[1],on='CCLE_ID',how='outer')
r=r.merge(b[['model_id','model_name','BROAD_ID','CCLE_ID']],on='CCLE_ID',how='left')
r.to_csv('/app/analysis/derived/ccle_breast_her2.tsv',sep='\t',index=False)
print(r.sort_values('ccle/CCLE_DepMap_18Q2_RNAseq_RPKM_20180502',ascending=False)[['model_name','ccle/CCLE_DepMap_18Q2_RNAseq_RPKM_20180502']].head(20).to_string(index=False))
