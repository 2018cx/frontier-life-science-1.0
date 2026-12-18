import pysam,pandas as pd,math,json
url='http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90000001-GCST90001000/GCST90000016/harmonised/GCST90000016.h.tsv.gz'
f=pysam.TabixFile(url,index='/app/analysis/gwas/GCST90000016.h.tsv.gz.tbi')
regions={'CALCA':('11',14466668,15472354),'CALCRL':('2',182343129,192448460)}
rows=[]
for gene,(chrom,start,end) in regions.items():
    for line in f.fetch(chrom,start,end):
        z=line.split('\t')
        try:
            p=float(z[7]); orr=float(z[4]); beta=math.log(orr)
            se=float(z[5]) if z[5] not in ('NA','.') else None
            if se is None:
                # Recover SE on log-odds scale from the two-sided P value when possible.
                from scipy.stats import norm
                zabs=norm.isf(p/2) if 0<p<1 else float('nan')
                se=abs(beta)/zabs if zabs>0 else None
            af=float(z[6]) if z[6] not in ('NA','.') else None
            rows.append(dict(study='GCST90000016_meta',locus=gene,chrom=chrom,pos=int(z[1]),
                ref=z[3],alt=z[2],rsid=z[11] if z[11] not in ('NA','.') else z[8],
                p=p,beta=beta,se=se,af=af))
        except Exception: continue
df=pd.DataFrame(rows)
df.to_csv('/app/analysis/gwas/GCST90000016_regions.tsv.gz',sep='\t',index=False,compression='gzip')
summary={}
for gene,d in df.groupby('locus'):
    top=d.loc[d.p.idxmin()]
    summary[gene]={'n_variants':len(d),'n_gws':int((d.p<5e-8).sum()),
      'top':{k:(float(v) if k in ['p','beta','se','af'] and pd.notna(v) else (None if k in ['p','beta','se','af'] else v)) for k,v in top.items()}}
print(json.dumps(summary,indent=2,default=lambda o:o.item()))
json.dump(summary,open('/app/analysis/gwas/harmonized_summary.json','w'),indent=2,default=lambda o:o.item())
