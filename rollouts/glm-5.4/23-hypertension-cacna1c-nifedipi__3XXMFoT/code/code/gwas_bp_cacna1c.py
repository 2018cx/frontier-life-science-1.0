"""UK Biobank BP/hypertension summary statistics: locus and gene-level analysis of CACNA1C.
Input : /app/data/derived/ukb/{sbp,dbp,icd_hypertension}.table (ModelScope dataset UKC/UKC-general-GWAS-V2)
Output: /app/analysis/tables/*.csv, /app/analysis/logs/gwas_summary.txt
"""
import pandas as pd, numpy as np, sqlite3, json, sys
from scipy.stats import norm, chi2
OUT='/app/analysis/tables'
log=open('/app/analysis/logs/gwas_summary.txt','w')
def P(*a):
    s=' '.join(str(x) for x in a); print(s); log.write(s+'\n'); log.flush()

def load(trait):
    d=pd.read_csv(f'/app/data/derived/ukb/{trait}.num.tsv',sep='\t',header=None,
            names=['CHROM','POS','EA','OA','ALT','EAF','BETA','SE','TSTAT','LP','VIF','nobs','QS'],
            dtype={'CHROM':'int16','POS':'int32','EA':'int8','OA':'int8','ALT':'int8','EAF':'float32','BETA':'float32','SE':'float32',
                   'TSTAT':'float32','LP':'float32','VIF':'float32','nobs':'int32','QS':'float32'},engine='c')
    # biallelic QC, common variants
    d['is_snv']=(d.EA>0)&(d.OA>0)
    d['maf']=np.minimum(d.EAF,1-d.EAF)
    d['qc']=d.is_snv & (d.SE>0) & (d.maf>=0.01) & (d.maf<=0.5) & (d.LP.notna()) & (d.BETA.notna())
    return d

# gene models (GRCh37, Ensembl 75)
c=sqlite3.connect('/app/data/derived/bioconductor/EnsDb.Hsapiens.v75/inst/extdata/EnsDb.Hsapiens.v75.sqlite')
g=pd.read_sql("select gene_id,gene_name,seq_name,seq_strand,seq_coord_system,gene_seq_start,gene_seq_end,gene_biotype from gene where gene_biotype='protein_coding'",c)
g['seq_name']=g.seq_name.astype(str).replace({'X':'23','Y':'24'})
g=g[g.seq_name.isin([str(i) for i in range(1,25)])]
g=g.sort_values(['seq_name','gene_seq_start']).reset_index(drop=True)
P('protein-coding genes (autosomes+XY):',len(g))

res={}
qc_desc={}
for trait in ['sbp','dbp','icd_hypertension']:
    d=load(trait); res[trait]=d
    q=d[d.qc]
    ok=np.isfinite(d.LP)&(d.SE>0)
    lp_from_beta=-np.log10(2*norm.sf(np.abs(d.BETA/d.SE)))
    P(f'[{trait}] rows={len(d)}  median|LP_reported-LP_from_BETA/SE|={np.nanmedian(np.abs(d.LP[ok]-lp_from_beta[ok])):.4f}  '
      f'max={np.nanmax(np.abs(d.LP[ok]-lp_from_beta[ok])):.4f}  median|T-BETA/SE|={np.nanmedian(np.abs(d.TSTAT[ok]-d.BETA[ok]/d.SE[ok])):.5f}')
    qc_desc[trait]=dict(n_all=int(len(d)),n_qc=int(len(q)),n_snv=int(d.is_snv.sum()),
        n_maf_lt_0_01=int((d.maf<0.01).sum()),n_se0=int((d.SE<=0).sum()),
        EAF_min=float(d.EAF.min()),EAF_max=float(d.EAF.max()),
        nobs_median=float(d.nobs.median()),VIF_q99=float(d.VIF.quantile(.99)),QS_min=float(d.QS.min()),
        n_gws_all=int((d.LP>7.301).sum()), chr1_max_pos=int(d[d.CHROM==1].POS.max()))
    P(f'[{trait}] QC: {qc_desc[trait]}')

# genome-wide context for SBP (and others): independent loci by distance clumping
def clump_loci(q, thr_lp=7.301, w=1_000_000):
    """Greedy distance clumping (no LD panel available): take most significant variant, drop all within w bp, repeat."""
    s=q[q.LP>thr_lp].sort_values('LP',ascending=False)
    lead=[]
    for chrom,grp in s.groupby('CHROM',sort=False):
        pos_sel=[]
        for r in grp.itertuples():
            if not any(abs(r.POS-p)<=w for p in pos_sel):
                pos_sel.append(r.POS); lead.append(r)
    return pd.DataFrame([{'CHROM':r.CHROM,'POS':r.POS,'EA':r.EA,'OA':r.OA,'EAF':r.EAF,'BETA':r.BETA,'SE':r.SE,'LP':r.LP,'maf':r.maf} for r in lead])

for trait in ['sbp','dbp','icd_hypertension']:
    q=res[trait][res[trait].qc]
    lead=clump_loci(q)
    lead['P']=10**(-lead.LP)
    lead.to_csv(f'{OUT}/gws_lead_loci_{trait}.csv',index=False)
    var=2*lead.EAF*(1-lead.EAF)*lead.BETA**2
    P(f'[{trait}] GWS variants (P<5e-8, QC pass)={int((q.LP>7.301).sum())}; distance-clumped loci (1Mb)={len(lead)}; '
      f'|BETA| of leads: median={lead.BETA.abs().median():.4f}, max={lead.BETA.abs().max():.4f}; '
      f'sum 2f(1-f)BETA^2 over clumped leads={var.sum():.4f} (trait units^2; LD ignored, so approximate)')
    if trait!='icd_hypertension':
        top=lead.sort_values('LP',ascending=False).head(15)
        P(f'[{trait}] top loci:'); P(top[['CHROM','POS','EAF','BETA','SE','LP']].to_string(index=False))

# CACNA1C locus
def locus(trait,gene,flank=100_000):
    d=res[trait]; row=g[g.gene_name==gene].iloc[0]
    lo,hi=row.gene_seq_start-flank,row.gene_seq_end+flank
    m=d[(d.CHROM==int(row.seq_name))&(d.POS>=lo)&(d.POS<=hi)]
    q=m[m.qc]
    return m,q,row

cav=['CACNA1C','CACNA1D','CACNA1S','CACNA1A','CACNA1B','CACNA1E','CACNA1F','CACNA1G','CACNA1H']
ctrl=['ACE','NPPA','NPR1','AGT','ATP2B1','SH2B3','FGF5','CACNB2','ADD1','NOS3','EDN1','KCNJ1','SLC12A3','WNK1','PRDM8','CYP17A1','PLCE1','TBX5','SH2B1','UMOD']
rows=[]
KEYS=set()
for gene in dict.fromkeys(cav+ctrl):
    for trait in res:
        m,q,row=locus(trait,gene)
        if len(q)==0: continue
        i=q.LP.idxmax(); r=q.loc[i]
        rows.append(dict(gene=gene,trait=trait,chrom=row.seq_name,start=int(row.gene_seq_start),end=int(row.gene_seq_end),
            n_var_window=int(len(m)),n_var_qc=int(len(q)),
            minP=float(10**(-r.LP)),lead_CHROM=int(r.CHROM),lead_POS=int(r.POS),lead_EA=r.EA,lead_OA=r.OA,lead_EAF=float(r.EAF),
            lead_BETA=float(r.BETA),lead_SE=float(r.SE),lead_LP=float(r.LP),
            n_P5e8=int((q.LP>7.301).sum()),n_P1e5=int((q.LP>5).sum()),n_P1e4=int((q.LP>4).sum()),
            max_abs_BETA_common=float(q.BETA.abs().max())))
loc=pd.DataFrame(rows);
for r in loc.itertuples(): KEYS.add((r.trait,r.lead_CHROM,r.lead_POS))
loc.to_csv(f'{OUT}/locus_cav_and_control_genes.csv',index=False)
P('\nLocus summary (gene body +/-100kb, MAF>=1% SNPs). minP = smallest P in window (no LD correction).')
for tr in res:
    P(f'--- {tr}'); P(loc[loc.trait==tr][['gene','n_var_qc','minP','lead_POS','lead_EAF','lead_BETA','lead_SE','n_P5e8','n_P1e5']].sort_values('minP').to_string(index=False))

# CACNA1C detailed locus table
for trait in res:
    m,q,row=locus(trait,'CACNA1C',flank=1_000_000)
    q.sort_values('LP',ascending=False).head(30).assign(ID='').to_csv(f'{OUT}/cacna1c_top_variants_{trait}.csv',index=False)
    P(f'\n[{trait}] CACNA1C +/-1Mb: QC variants={len(q)}; top 10:'); 
    P(q.sort_values('LP',ascending=False).head(10)[['POS','EA','OA','EAF','BETA','SE','LP']].to_string(index=False))
    # distance-clumped (250kb) signals inside the window
    sub=q.sort_values('LP',ascending=False); sel=[]
    for r in sub.itertuples():
        if all(abs(r.POS-p)>250_000 for p in sel): sel.append(r.POS)
    P(f'[{trait}] CACNA1C +/-1Mb: distinct 250kb-separated signals with P<1e-5: {sum(1 for r in sub.itertuples() if r.LP>5 and any(abs(r.POS-p)<=250_000 for p in sel))}; '
      f'lead P={10**(-sub.LP.iloc[0]):.3g}')

# gene-level conservative test: min P x number of QC variants in gene body (Bonferroni over correlated tests => valid upper bound on P)
genes=g[['gene_id','gene_name','seq_name','gene_seq_start','gene_seq_end']].copy()
def gene_level(trait):
    d=res[trait]; q=d[d.qc].copy()
    # assign each variant to genes via interval search per chromosome
    out=[]
    for chrom,grp in genes.groupby('seq_name'):
        v=q[q.CHROM==int(chrom)].sort_values('POS')
        if len(v)==0: continue
        starts=np.searchsorted(v.POS.values,grp.gene_seq_start.values,side='left')
        ends=np.searchsorted(v.POS.values,grp.gene_seq_end.values,side='right')
        pos=v.POS.values; lp=v.LP.values
        for (gi,row),s,e in zip(grp.iterrows(),starts,ends):
            n=e-s
            if n==0: out.append((row.gene_name,0,np.nan,np.nan,np.nan)); continue
            mx=lp[s:e].max()
            out.append((row.gene_name,int(n),float(10**(-mx)),float(min(1.0,10**(-mx)*n)),float(mx)))
    o=pd.DataFrame(out,columns=['gene','n_var','minP','geneP_bonf','maxLP'])
    return o
gl={}
for trait in res:
    o=gene_level(trait); o=o.sort_values('minP').reset_index(drop=True); o['rank_minP']=np.arange(1,len(o)+1)
    o['rank_bonf']=o.geneP_bonf.rank(method='min')
    gl[trait]=o; o.to_csv(f'{OUT}/gene_level_all_genes_{trait}.csv',index=False)
    c_=o[o.gene=='CACNA1C'].iloc[0]
    P(f'\n[{trait}] gene-level (n={len(o)} genes with >=1 QC variant): genes with bonferroni-conservative geneP<0.05: {int((o.geneP_bonf<0.05).sum())}; '
      f'<0.05/n_genes: {int((o.geneP_bonf<0.05/len(o)).sum())}')
    P(f'[{trait}] CACNA1C rank by minP={int(c_.rank_minP)}/{len(o)}, by conservative geneP={int(c_.rank_bonf)}; n_var={int(c_.n_var)}; minP={c_.minP:.3g}; geneP_bonf={c_.geneP_bonf:.3g}')
    P(f'[{trait}] top 12 genes: '+', '.join(f"{r.gene}({r.minP:.1e})" for r in o.head(12).itertuples()))
    P(f'[{trait}] selected genes: '+', '.join(f"{r.gene}({r.minP:.1e};bonf={r.geneP_bonf:.2g};rank={int(r.rank_minP)})" for r in o.itertuples() if r.gene in dict.fromkeys(cav+ctrl)))
B='ACGT'
def decode(x): return B[x-1] if x>0 else '-'
loc['lead_EA']=loc.lead_EA.map(decode); loc['lead_OA']=loc.lead_OA.map(decode)
def lookup():
    ids={}
    for trait in res:
        want={(c,p) for (t,c,p) in KEYS if t==trait}
        if not want: continue
        with open(f'/app/data/derived/ukb/{trait}.table') as fh:
            next(fh)
            for line in fh:
                f=line.rstrip('\n').split('\t')
                k=(int(f[0]),int(f[2]))
                if k in want: ids[(trait,)+k]=f[1]
    return ids
ids=lookup()
loc['lead_ID']=[ids.get((r.trait,r.lead_CHROM,r.lead_POS),'NA') for r in loc.itertuples()]
loc.to_csv(f'{OUT}/locus_cav_and_control_genes.csv',index=False)
P('\nLocus summary with rsIDs:'); P(loc[['gene','trait','minP','lead_ID','lead_POS','lead_EA','lead_OA','lead_EAF','lead_BETA','lead_SE']].to_string(index=False))
json.dump(qc_desc,open(f'{OUT}/gwas_qc.json','w'),indent=1)
P('\nDONE')
