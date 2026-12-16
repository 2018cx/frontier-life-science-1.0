import zipfile,os,re
import pandas as pd
P='/app/data/raw/gwas-catalog-associations-full.zip'; OUT='/app/analysis/tables'; os.makedirs(OUT,exist_ok=True)
z=zipfile.ZipFile(P); f=z.open(z.namelist()[0])
use=['PUBMEDID','FIRST AUTHOR','DATE','STUDY','DISEASE/TRAIT','INITIAL SAMPLE SIZE','REPLICATION SAMPLE SIZE','REGION','CHR_ID','CHR_POS','REPORTED GENE(S)','MAPPED_GENE','UPSTREAM_GENE_ID','DOWNSTREAM_GENE_ID','SNP_GENE_IDS','STRONGEST SNP-RISK ALLELE','SNPS','SNP_ID_CURRENT','CONTEXT','INTERGENIC','RISK ALLELE FREQUENCY','P-VALUE','PVALUE_MLOG','OR or BETA','95% CI (TEXT)']
chunks=[]; n=0
for d in pd.read_csv(f,sep='\t',usecols=use,dtype=str,chunksize=200000,low_memory=False):
 n+=len(d)
 s=d.fillna('').astype(str).agg('|'.join,axis=1)
 m=s.str.contains(r'MAPT|ENSG00000186868',case=False,regex=True)
 if m.any(): chunks.append(d[m].copy())
 print('read',n,'MAPT rows',sum(len(x) for x in chunks),flush=True)
r=pd.concat(chunks,ignore_index=True) if chunks else pd.DataFrame(columns=use)
r.to_csv(f'{OUT}/GWAS_catalog_MAPT_rows.tsv',sep='\t',index=False)
print('total',len(r)); print(r[['DISEASE/TRAIT','REPORTED GENE(S)','MAPPED_GENE','SNPS','P-VALUE','OR or BETA','PUBMEDID']].head(100).to_string(index=False))
# AD/AD-related traits among MAPT rows
ad=r[r['DISEASE/TRAIT'].str.contains('Alzheimer|dementia|cognitive',case=False,na=False)]
ad.to_csv(f'{OUT}/GWAS_catalog_MAPT_AD_related.tsv',sep='\t',index=False)
print('\nAD-related MAPT rows',len(ad)); print(ad[['DISEASE/TRAIT','REPORTED GENE(S)','MAPPED_GENE','SNPS','P-VALUE','OR or BETA','PUBMEDID']].to_string(index=False))
# all MAPT trait counts
print('\nMAPT trait counts'); print(r['DISEASE/TRAIT'].value_counts().head(50).to_string())
