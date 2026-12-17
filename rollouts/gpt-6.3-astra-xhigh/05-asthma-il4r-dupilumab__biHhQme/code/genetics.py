import pysam, pandas as pd, numpy as np
from pathlib import Path
traits=['J10_ASTHMA_EXMORE','ALLERG_ASTHMA','NONALLERG_ASTHMA_EXMORE','ASTHMA_CHILD_EXMORE','ASTHMA_EOSINOPHIL_SUGG','ASTHMA_MIXED_EXMORE']
base='https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_'
rows=[]; headers=None
for trait in traits:
 u=base+trait+'.gz';idx=u+'.tbi';t=pysam.TabixFile(u,index=idx);print(trait,'chromosomes',len(t.contigs))
 # coordinate slice includes IL4R plus broad nearby window, GRCh38
 got=[x for x in t.fetch('16',27200000,27450000)]
 if not got:print('empty');continue
 columns=['chrom','pos','ref','alt','rsids','nearest_genes','pval','mlogp','beta','sebeta','af_alt','af_alt_cases','af_alt_controls']
 df=pd.DataFrame([x.split('\t') for x in got],columns=columns)
 for c in ['pos','pval','mlogp','beta','sebeta']:df[c]=pd.to_numeric(df[c],errors='coerce')
 for label,lo,hi in [('IL4R',27313462,27365558),('IL4R_flank',27290000,27390000),('locus',27200000,27450000)]:
  z=df[(df.pos>=lo)&(df.pos<=hi)]
  if label=='IL4R':
   lead=z.loc[z.pval.idxmin()] if len(z) else None
   print(' ',label,'n',len(z),'minp',lead.to_dict() if lead is not None else None)
   for _,r in z.nsmallest(10,'pval').iterrows():rows.append(dict(trait=trait,scope=label,**r.to_dict()))
  elif label=='IL4R_flank':print(' ',label,'n',len(z),'p<5e-8',int((z.pval<5e-8).sum()),'minp',z.loc[z.pval.idxmin(),['pos','ref','alt','rsids','nearest_genes','pval','beta','sebeta']].to_dict() if len(z) else None)
  else:print(' ',label,'n',len(z),'p<5e-8',int((z.pval<5e-8).sum()),'top',z.nsmallest(5,'pval')[['pos','ref','alt','rsids','nearest_genes','pval','beta','sebeta']].to_dict('records') if len(z) else None)
 t.close()
out=Path('/app/analysis/tables/finngen_IL4R_locus_top10.tsv');pd.DataFrame(rows).to_csv(out,sep='\t',index=False);print('wrote',out,len(rows))
