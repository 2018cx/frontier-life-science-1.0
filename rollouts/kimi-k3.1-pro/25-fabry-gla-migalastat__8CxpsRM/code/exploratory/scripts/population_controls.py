from pathlib import Path
import pandas as pd, numpy as np,pysam,requests,json,re,collections,time
from Bio import SeqIO
ROOT=Path('/app');DER=ROOT/'data/derived';RAW=ROOT/'data/raw'
# Load one per record approximating clinical record next can choose NM_000169 HGVS exact, not all projection duplicates.
rows=pd.read_csv(DER/'ClinVar_GLA_unique_accessions.tsv',sep='\t').drop_duplicates('accession')
small=rows[rows.type.isin(['single nucleotide variant','Deletion','Duplication','Indel','Insertion','Microsatellite','Haplotype']) & rows.spdi.notna() & rows.grch38_pos.notna()]
P_L=small[small.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])]
print('primary GLA records',len(rows),'small unique accessions',len(small),'P_L',len(P_L),flush=True)
# vcf uses REF-as-given for insertions/deletions sometimes SPDI has one base offset. Match exact or shifted left/right; indel trimming keeps ambiguity out.
import itertools
for source,f in [('genomes', pysam.VariantFile('https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/gnomad.genomes.v4.1.sites.chrX.vcf.bgz')),('exomes',pysam.VariantFile('https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes/gnomad.exomes.v4.1.sites.chrX.vcf.bgz'))]:
 raw=pysam.TabixFile if False else None
 out=rows[rows.type.isin(['single nucleotide variant','Deletion','Duplication','Indel','Insertion','Microsatellite']) & rows.spdi.notna() & rows.grch38_pos.notna()].copy().drop_duplicates('accession')
 allrecords=[];interval_lo=int(out.grch38_pos.min())-200;interval_hi=int(out.grch38_pos.max())+200
 for variant in f.fetch('chrX',interval_lo-1,interval_hi):
  for alt in variant.alts:
   allrecords.append({'ac':int(variant.info['AC'][variant.alts.index(alt)]),'an':int(variant.info['AN']),'pos':int(variant.pos),'ref':variant.ref,'alt':alt,'pos_ref':(int(variant.pos),variant.ref),'ac_xx':int(variant.info['AC_XX'][variant.alts.index(alt)]),'an_xx':int(variant.info['AN_XX']),'ac_xy':int(variant.info['AC_XY'][variant.alts.index(alt)]),'an_xy':int(variant.info['AN_XY']),'filter':','.join(variant.filter.keys())})
 gp=pd.DataFrame(allrecords);print(source,'raw individual alternate alleles in GLA interval',len(gp),flush=True)
 results=[]
 for _,row in out.iterrows():
  _,p,r,a=row.spdi.split(':');p=int(p)+1;ori=(p,r,a)
  # SPDI p is zero based insertion coordinate use p itself as VCF if SPDI ref empty (insertion between p and p+1)
  variants=[ori] if r else [(p,r,a),(p-1,r,a),(p+1,r,a)]
  hit=None;hitmode=None
  for p1,r1,a1 in variants:
   subset=gp[(gp.pos==p1)&(gp.ref==r1)&(gp.alt==a1)]
   if len(subset):
    hit=subset.iloc[0];hitmode='SPDI_plus_offset'+str(p1-p);break
   # canonical normalize predictive trim right only padding conclusion? must also left trim would not shift ref anchor if canonical. Later raw exact if no effect.
  if hit is None:
   results.append({'accession':row.accession,'matched':False,'AF':0.0,'AC':0,'AN':0.0,'AC_XX':0,'AC_XY':0,'match_method':'not exact observed alternative'})
  else:
   results.append({'accession':row.accession,'matched':True,'AF':hit.ac/hit.an,'AC':hit.ac,'AN':hit.an,'AC_XX':hit.ac_xx,'AC_XY':hit.ac_xy,'match_method':hitmode,'gnomad_pos':hit.pos,'gnomad_ref':hit.ref,'gnomad_alt':hit.alt})
 print('matched',source,sum(x['matched'] for x in results),'of',len(results),'returns other alleles',len(set(out.accession))-sum(x['matched'] for x in results),flush=True)
 result=pd.DataFrame(results)
 out[labelsuffix if False else 'group']=np.where(out.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic']), 'P_L', 'not_PLP')
 result['group']=out['group'].to_numpy()
 result=result[result.AC>0 | result.AN.isna() | ~result.matched]
 for label,members in [('P_L',result.group=='P_L'),('not_PLP',result.group=='not_PLP')]:
  g=pd.concat([out[members.to_numpy()].reset_index(drop=True),result[members].reset_index(drop=True)],axis=1)
  print(source,label,'n',len(g),'observed_median_AN',g.AN.median(),'matched',int((g.AC>0).sum()),'AF>1e-4',int((g.AF>1e-4).sum()),'AF>1e-3',int((g.AF>1e-3).sum()),flush=True)
  print(g[['accession','title','classification','AC','AN','AF','match_method']].sort_values('AF',ascending=False).head(10).to_string(index=False),flush=True)
  g.to_csv(DER/f'GLA_gnomAD_{source}_{label}_control.tsv',sep='	',index=False)
