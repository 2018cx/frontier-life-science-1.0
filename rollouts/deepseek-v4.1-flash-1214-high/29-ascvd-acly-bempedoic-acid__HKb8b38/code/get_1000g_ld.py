import pysam,pandas as pd,numpy as np,json,time
x=pd.read_csv('/app/analysis/eqtlgen_ACLY.tsv',sep='\t'); target=set(x.SNP); posmap={int(v):g for v,g in x.groupby('SNPPos')}
url='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr17.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz'
print('opening')
v=pysam.VariantFile(url,index_filename=url+'.tbi')
# EUR superpopulation samples from 1000 Genomes panel API FTP
sample=pd.read_csv('https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel',sep='\t')
eur=set(sample.loc[sample.super_pop=='EUR','sample'])
samples=[s for s in v.header.samples if s in eur]
print('eur',len(samples))
G={}; alleles={}
for rec in v.fetch('17',39800000,41000000):
 if rec.pos in posmap:
  a=[]
  for s in samples:
   gt=rec.samples[s].get('GT',(None,None)); idx=[q for q in gt if q is not None]
   a.append(sum(idx) if len(idx)==2 and idx[0] != idx[1] else (None if any(q is None for q in gt) else sum(idx)))
  for row in posmap[rec.pos].itertuples():
   G[row.SNP]=a; alleles[row.SNP]=(rec.ref,rec.alts[0])
print('found',len(G))
# pairwise correlation for list order sorted significance
ids=x.sort_values('Pvalue').SNP.tolist(); ids=[s for s in ids if s in G]
A=np.array([G[s] for s in ids],dtype=float)
M=pd.DataFrame(A).T
print('NA fraction',M.isna().mean().mean())
# correlation of dosage across individuals; fill missing with column mean for matrix calculation
M=M.fillna(M.mean()); C=np.corrcoef(M.values,rowvar=False)
pd.DataFrame(C,index=ids,columns=ids).to_csv('/app/analysis/acly_1000g_eur_ld.tsv.gz',sep='\t')
# clump greedy order, signed r2 threshold .05 within 1 Mb
chosen=[]; selectedpos=[]
for i,s in enumerate(ids):
 if all(abs(C[i,j]) < 0.2 for j in chosen):
  chosen.append(i); selectedpos.append((s,float(x.loc[x.SNP==s,'Pvalue'].iloc[0]),float(x.loc[x.SNP==s,'SNPPos'].iloc[0])))
print('chosen',selectedpos)
json.dump(selectedpos,open('/app/analysis/acly_1000g_clumped.json','w'),indent=2)
json.dump(alleles,open('/app/analysis/acly_1000g_alleles.json','w'))
