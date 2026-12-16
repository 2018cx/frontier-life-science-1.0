import pandas as pd, numpy as np
from pathlib import Path
R=Path('/app/data/raw');O=Path('/app/analysis/tables')
primary=pd.read_csv(R/'GCST90038616_IL4R_pm1Mb.tsv',sep='\t')
ukb=pd.read_csv(R/'GCST008916_IL4R_pm1Mb.tsv',sep=r'\s+')
tagc=pd.read_csv(R/'GCST005212_IL4R_pm1Mb.tsv',sep='\t')
multi=pd.read_csv(R/'GCST90018795_IL4R_pm1Mb.tsv',sep='\t')
eqtl=pd.read_csv(R/'eQTLGen_IL4R_full_cis.tsv',sep='\t')
# GCST90018795 has no rsID column. Infer an ID only where position and the
# unordered allele pair match one variant in the primary asthma or eQTL file.
lookup={}
for src,idcol,poscol,ea,oa in [
    (primary,'variant_id','base_pair_location','effect_allele','other_allele'),
    (eqtl,'SNP','SNPPos','AssessedAllele','OtherAllele')]:
    for _,q in src.iterrows():
        if pd.notna(q[idcol]):
            key=(int(q[poscol]),frozenset([str(q[ea]),str(q[oa])]))
            lookup.setdefault(key,set()).add(str(q[idcol]))
def infer_ids(df):
    out=[]
    for _,q in df.iterrows():
        hits=lookup.get((int(q.base_pair_location),
                         frozenset([str(q.effect_allele),str(q.other_allele)])),set())
        out.append(sorted(hits)[0] if len(hits)==1 else None)
    return out
multi['inferred_variant_id']=infer_ids(multi)
rows=[]
def add(study,df,idcol,poscol,ea,oa,beta,se,p,build,lead_p):
 for rs in ['rs1110470','rs3785356','rs3024664','rs1805010','rs1981551','rs7184464']:
  x=df[df[idcol]==rs]
  if not len(x): continue
  x=x.iloc[0]; e=eqtl[eqtl.SNP==rs]
  row={'study':study,'build':build,'variant':rs,'position':int(x[poscol]),'effect_allele':x[ea],'other_allele':x[oa],
       'beta':x[beta],'se':x[se],'p':x[p]}
  if len(e):
   e=e.iloc[0]
   if e.AssessedAllele==x[ea] and e.OtherAllele==x[oa]: sign=1
   elif e.AssessedAllele==x[oa] and e.OtherAllele==x[ea]: sign=-1
   else: sign=np.nan
   row.update({'eQTLGen_z_aligned':sign*e.Zscore,'eQTLGen_p':e.Pvalue})
  rows.append(row)
add('GCST90038616',primary,'variant_id','base_pair_location','effect_allele','other_allele','beta','standard_error','p_value','GRCh37',None)
add('GCST008916',ukb,'SNP','BP','A1','A2','BETA','SE','P','GRCh37',None)
add('GCST005212',tagc,'hm_rsid','hm_pos','hm_effect_allele','hm_other_allele','multiancestry_beta_rand','multiancestry_se_rand','multiancestry_pval_rand','GRCh38',None)
add('GCST90018795',multi,'inferred_variant_id','base_pair_location','effect_allele','other_allele','beta','standard_error','p_value','GRCh37',None)
out=pd.DataFrame(rows);out.to_csv(O/'IL4R_asthma_GWAS_key_variant_convergence.csv',index=False)
# study-level lead in the window
leads=[]
for study,df,idcol,poscol,beta,se,p,build in [
 ('GCST90038616',primary,'variant_id','base_pair_location','beta','standard_error','p_value','GRCh37'),
 ('GCST008916',ukb,'SNP','BP','BETA','SE','P','GRCh37'),
 ('GCST005212',tagc,'hm_rsid','hm_pos','multiancestry_beta_rand','multiancestry_se_rand','multiancestry_pval_rand','GRCh38')]:
 x=df.loc[df[p].idxmin()];leads.append({'study':study,'build':build,'lead_variant':x[idcol],'position':int(x[poscol]),'beta':x[beta],'se':x[se],'p':x[p]})
x=multi.loc[multi.p_value.idxmin()]
leads.append({'study':'GCST90018795','build':'GRCh37','lead_variant':x.inferred_variant_id,
              'position':int(x.base_pair_location),'beta':x.beta,'se':x.standard_error,'p':x.p_value})
pd.DataFrame(leads).to_csv(O/'IL4R_asthma_GWAS_window_leads.csv',index=False)
print(pd.DataFrame(leads).to_string(index=False));print('\n',out.to_string(index=False))
