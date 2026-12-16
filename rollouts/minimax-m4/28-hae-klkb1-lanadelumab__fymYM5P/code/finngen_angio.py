#!/usr/bin/env python3
import pysam, pandas as pd, numpy as np, json, math
p='/app/analysis/data_raw/finngen_R11_I9_ANGIO.gz'
tb=pysam.TabixFile(p)
regions={'KLKB1':('4',186208979,186258471),'SERPING1':('11',57597387,57619171),'F12':('5',177402141,177409564),'PLG':('6',160702238,160754097),'KNG1':('3',186717348,186744410)}
rows=[]
for gene,(chrom,start,end) in regions.items():
 recs=list(tb.fetch(chrom,start-1,end))
 vals=[]
 for line in recs:
  x=line.split('\t'); vals.append(x)
 d=pd.DataFrame(vals,columns=['chrom','pos','ref','alt','rsids','nearest_genes','pval','mlogp','beta','sebeta','af_alt','af_alt_cases','af_alt_controls'])
 for c in ['pos','pval','mlogp','beta','sebeta','af_alt','af_alt_cases','af_alt_controls']:d[c]=pd.to_numeric(d[c],errors='coerce')
 d.to_csv(f'/app/analysis/tables/finngen_I9_ANGIO_{gene}.tsv',sep='\t',index=False)
 top=d.sort_values('pval').head(5)
 rows.append(dict(gene=gene,region=f'{chrom}:{start}-{end}',variants=len(d),min_p=d.pval.min(),gene_bonferroni=float(d.pval.min()*len(d)),genomewide_sig=int((d.pval<5e-8).sum()),min_p_variant=top.iloc[0].rsids if len(top) else None,min_p_pos=int(top.iloc[0].pos) if len(top) else None,min_p_beta=float(top.iloc[0].beta) if len(top) else None,min_p_af_cases=float(top.iloc[0].af_alt_cases) if len(top) else None,min_p_af_controls=float(top.iloc[0].af_alt_controls) if len(top) else None))
print(pd.DataFrame(rows).to_string(index=False))
pd.DataFrame(rows).to_csv('/app/analysis/tables/finngen_I9_ANGIO_gene_summary.tsv',sep='\t',index=False)
# Estimate case fraction and effective sample size from a common-variant slice.
vals=[]
for line in tb.fetch('1',0,50_000_000):
 x=line.split('\t')
 try:
  p=float(x[10]);pc=float(x[11]);p0=float(x[12]);se=float(x[9])
 except:continue
 if 0.05<=p<=0.5 and se>0 and np.isfinite(pc+p0):vals.append((p,pc,p0,se))
a=np.array(vals);p,pc,p0,se=a.T
ratio=(p-p0)/(pc-p0);good=np.isfinite(ratio)&(np.abs(pc-p0)>1e-4)
f=float(np.median(ratio[good]))
neff=1/(2*p*(1-p)*se**2)
summary=dict(endpoint='I9_ANGIO',sample_variants=len(a),case_fraction_median=f,case_fraction_iqr=[float(np.quantile(ratio[good],.25)),float(np.quantile(ratio[good],.75))],neff_median=float(np.median(neff)),neff_iqr=[float(np.quantile(neff,.25)),float(np.quantile(neff,.75))],implied_total_N_median=float(np.median(neff)/(4*f*(1-f))),implied_cases_median=float(np.median(neff)/(4*f*(1-f))*f))
print(json.dumps(summary,indent=1));json.dump(summary,open('/app/analysis/tables/finngen_I9_ANGIO_sample_size_estimate.json','w'),indent=1)
