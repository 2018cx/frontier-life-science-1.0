"""FinnGen R12 psoriasis (L12_PSORIASIS): TYK2-locus variants and genome-wide locus rank. Streamed to keep memory low."""
import pandas as pd, numpy as np, json, gzip
cols=['#chrom','pos','ref','alt','rsids','nearest_genes','pval','mlogp','beta','sebeta','af_alt','af_alt_cases','af_alt_controls']
targets=['rs34536443','rs2304256','rs12720356','rs280519','rs35251378','rs11085725','rs12720240']
trows=[]; n=0; minp=1; lead=[]
with gzip.open('/app/data/raw/finngen/R12_L12_PSORIASIS_full.gz','rt') as f:
    f.readline()
    for chunk in pd.read_csv(f,sep='\t',names=cols,header=None,usecols=['#chrom','pos','ref','alt','rsids','pval','beta','sebeta','af_alt'],dtype={'rsids':str},chunksize=500000):
        n+=len(chunk); minp=min(minp,chunk.pval.min())
        lead.append(chunk[chunk.pval<5e-8])
        trows.append(chunk[chunk.rsids.isin(targets)])
df=pd.concat(trows); lead=pd.concat(lead)
print('FinnGen R12 L12_PSORIASIS variants:',n,' min p %.2e'%minp,' n p<5e-8: %d'%len(lead))
out={}
for _,r in df.iterrows():
    z=r.beta/r.sebeta
    print('%s chr%s:%d %s>%s beta=%.3f se=%.3f z=%.2f p=%.2e AF=%.4f OR=%.3f'%(r.rsids,r['#chrom'],r.pos,r.ref,r.alt,r.beta,r.sebeta,z,r.pval,r.af_alt,np.exp(r.beta)))
    out[r.rsids]=dict(pos=int(r.pos),ref=r.ref,alt=r.alt,beta=float(r.beta),se=float(r.sebeta),z=float(z),p=float(r.pval),af=float(r.af_alt),OR=float(np.exp(r.beta)))
lead['key']=lead['#chrom'].astype(str)+'_'+(lead.pos//1000000).astype(str)
loci=lead.groupby('key').pval.min().sort_values()
print('1-Mb bins with p<5e-8: %d; TYK2 bin (19_10) rank %d (p=%.2e)'%(len(loci),list(loci.index).index('19_10')+1,loci['19_10']))
print('top 10 bins:'); print(loci.head(10).to_string())
out['locus_rank']={'n_variants':n,'n_bins':int(len(loci)),'tyk2_bin_rank':int(list(loci.index).index('19_10')+1),'tyk2_bin_minp':float(loci['19_10']),'top_bins':{k:float(v) for k,v in loci.head(10).items()}}
json.dump(out,open('/app/analysis/tables/finngen_psoriasis_tyk2_variants.json','w'),indent=1)
