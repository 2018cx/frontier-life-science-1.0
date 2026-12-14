import pandas as pd, numpy as np
G='/app/analysis/gwas'
eq=pd.read_csv(f'{G}/eqtl_windows_all.tsv',sep='\t',dtype={'chromosome':str})
fg=pd.read_csv(f'{G}/finngen_windows.tsv',sep='\t',dtype={'chrom':str}).rename(columns={'chrom':'chr','pos':'pos','pval':'p_fg','rsids':'rs_fg','beta':'b_fg'})
uk=pd.read_csv(f'{G}/ukb_windows.tsv',sep='\t',dtype={'chromosome':str}).rename(columns={'chromosome':'chr','base_pair_location':'pos','p_value':'p_uk','rs_id':'rs_uk','beta':'b_uk'})
me=pd.read_csv(f'{G}/me_windows.tsv',sep='\t',dtype={'chromosome':str}).rename(columns={'chromosome':'chr','base_pair_location':'pos','p_value':'p_me','rsid':'rs_me','beta':'b_me'})
# top CALCRL artery eQTL variants (target gene)
art=eq[(eq.tissue=='artery_aorta')&(eq.molecular_trait_id=='ENSG00000064989')].sort_values('pvalue').head(12)
def gwas_lookup(pos, c='2'):
    rows=[]
    for df,pc,bc in [(fg,'p_fg','b_fg'),(uk,'p_uk','b_uk'),(me,'p_me','b_me')]:
        h=df[(df.chr==c)&(df.pos==pos)]
        if len(h):
            r=h.loc[h[pc].idxmin()]; rows.append(f"{pc}={r[pc]:.2e}({r[bc]:+.3f})")
    return ' | '.join(rows)
print('=== CALCRL artery-aorta eQTL lead variants vs migraine GWAS ===')
for _,r in art.iterrows():
    print(r.rsid, int(r.position), 'eQTL p=%.1e beta=%.2f'%(r.pvalue,r.beta), '||', gwas_lookup(int(r.position)))
# RAMP1 lead eQTL variants
print('\n=== RAMP1-region lead eQTL variants (thyroid) vs migraine GWAS ===')
ra=eq[(eq.tissue=='thyroid')&(eq.locus=='RAMP1')].sort_values('pvalue').head(8)
for _,r in ra.iterrows():
    print(r.rsid, int(r.position), r.molecular_trait_id, 'eQTL p=%.1e'%r.pvalue, '||', gwas_lookup(int(r.position)))
# CALCA multiethnic GWAS lead rs1496162: what is its best eQTL record anywhere?
print('\n=== rs1496162 (multiethnic CALCA GWAS lead) eQTL records ===')
h=eq[eq.rsid=='rs1496162'].sort_values('pvalue')
print(h[['tissue','molecular_trait_id','pvalue','beta']].head(10).to_string(index=False) if len(h) else 'not in eQTL window table')
