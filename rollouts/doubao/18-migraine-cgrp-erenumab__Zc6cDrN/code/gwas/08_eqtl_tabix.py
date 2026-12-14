import time
import pandas as pd, numpy as np, pysam
BASE='https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015'
TISSUES={'QTD000341':'thyroid','QTD000131':'artery_aorta','QTD000186':'brain_hypothalamus',
         'QTD000201':'brain_spinal_cord','QTD000286':'tibial_nerve','QTD000301':'pituitary'}
WINDOWS={'CALCA_CALCB':('11',14654997,15333701),'CALCRL':('2',187091946,187698506),'RAMP1':('2',237608893,238173438)}
TARGETS={'ENSG00000110680':'CALCA','ENSG00000175868':'CALCB','ENSG00000064989':'CALCRL','ENSG00000132329':'RAMP1'}
GWAS_LEADS=['rs1496162','rs7930346','rs903808','rs3061019','rs11893893','rs3820819','rs10929243']
COLS=['molecular_trait_id','chromosome','position','ref','alt','variant','ma_samples','maf','pvalue','beta','se','type','ac','an','r2','object_id','gene_id','median_tpm','rsid']
def robust_fetch(url, c, lo, hi, tries=5):
    for k in range(tries):
        try:
            tb=pysam.TabixFile(url)  # fresh connection each attempt
            return [line.split('\t') for line in tb.fetch(c,lo,hi)]
        except Exception as e:
            time.sleep(2+k)
    return None
allrows=[]; failures=[]
for qtd,tissue in TISSUES.items():
    url=f'{BASE}/{qtd}/{qtd}.all.tsv.gz'
    for locus,(c,lo,hi) in WINDOWS.items():
        rows=robust_fetch(url,c,lo,hi)
        if rows is None:
            failures.append((tissue,locus)); print('FAIL',tissue,locus,flush=True); continue
        if not rows: continue
        df=pd.DataFrame(rows,columns=COLS[:len(rows[0])])
        df['pvalue']=pd.to_numeric(df.pvalue,errors='coerce'); df['beta']=pd.to_numeric(df.beta,errors='coerce')
        df['tissue']=tissue; df['locus']=locus; allrows.append(df)
    print(tissue,'ok',flush=True)
big=pd.concat(allrows,ignore_index=True)
big.to_csv('/app/analysis/gwas/eqtl_windows_all.tsv',sep='\t',index=False)
print('failures:',failures)
print('total window eQTL rows:',len(big))
g=big[big.molecular_trait_id.isin(TARGETS)].copy(); g['gene']=g.molecular_trait_id.map(TARGETS)
sig=g[g.pvalue<5e-8].sort_values('pvalue')
print('\nGWS eQTL records for target genes:',len(sig),'of',len(g))
print(sig.groupby(['tissue','gene']).size().to_string())
print('\nstrongest eQTL per tissue/gene:')
print(sig.sort_values('pvalue').groupby(['tissue','gene']).head(2)[['tissue','gene','rsid','position','pvalue','beta','maf']].head(30).to_string(index=False))
h=big[big.rsid.isin(GWAS_LEADS)].sort_values('pvalue')
h.to_csv('/app/analysis/gwas/eqtl_lead_variants.tsv',sep='\t',index=False)
print('\nGWAS lead variants appearing as eQTL variants:',h.rsid.nunique(),'records',len(h))
print(h[['tissue','locus','rsid','molecular_trait_id','pvalue','beta']].head(30).to_string(index=False))
