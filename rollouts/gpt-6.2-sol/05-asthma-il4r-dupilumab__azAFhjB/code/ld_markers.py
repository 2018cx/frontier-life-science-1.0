import requests,pysam,pathlib,concurrent.futures,pandas as pd,numpy as np
from coloc import fg,ends
P=pathlib.Path('/app/data/raw'); B='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_phased/'; name='CCDG_14151_B01_GRM_WGS_2020-08-05_chr16.filtered.shapeit2-duohmm-phased.vcf.gz'
pnl=pd.read_csv(P/'integrated_call_samples_v3.20130502.ALL.panel',sep='\t');eu=pnl[pnl.super_pop=='EUR']; pops={'FIN':eu['pop']=='FIN','EUR':eu['pop'].str.len()>0};
markers=['rs144651842','rs74630264','rs76715626','rs2283563','rs3024560','rs1805010','rs1801275','rs6498011','rs8060025','rs2239348','rs117304401'];g=fg(ends[0]); rows={};
with pysam.VariantFile(B+name,index_filename=str(P/(name+'.tbi'))) as f:
 f.subset_samples(eu['sample'].tolist()); assert set(f.header.samples)==set(eu['sample']);
 for a in g[g.rsid.isin(markers)].itertuples():
  for r in f.fetch('chr16',a.pos-1,a.pos):
   if a.pos==r.pos and a.ref==r.ref and a.alt in r.alts:
    ix=r.alts.index(a.alt)+1;rows[a.rsid]=[sum(b==ix for b in r.samples[s]['GT']) if None not in r.samples[s]['GT'] else np.nan for s in eu['sample']]; break
X=pd.DataFrame(rows,index=eu['sample']);X.to_csv('/app/analysis/tables/ref_marker_dosage.tsv.gz',sep='\t')
for n,ix in pops.items():
 y=X.loc[list(ix)];print(n,'n',len(y),'AF',y.mean().div(2).round(4).to_dict()); print(y.corr().round(3).to_string());print('r2 for lead variants');print(y.corr().pow(2).loc[[x for x in ['rs144651842','rs2283563','rs6498011'] if x in y]].round(3).to_string());
