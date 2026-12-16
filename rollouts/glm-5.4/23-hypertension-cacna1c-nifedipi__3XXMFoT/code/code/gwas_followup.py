"""Follow-up of the CACNA1C BP signal: lead-variant effects across traits, variance accounted for,
neighbouring genes, QC values at the lead variant, and a locus figure."""
import pandas as pd, numpy as np, sqlite3, json
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
OUT='/app/analysis/tables'; FIG='/app/analysis/figures'
LOG=open('/app/analysis/logs/gwas_followup_summary.txt','w')
def P(*a):
    s=' '.join(str(x) for x in a); print(s); LOG.write(s+'\n')
B='ACGT'
def load(t):
    return pd.read_csv(f'/app/data/derived/ukb/{t}.num.tsv',sep='\t',header=None,
        names=['CHROM','POS','EA','OA','ALT','EAF','BETA','SE','TSTAT','LP','VIF','nobs','QS'],
        dtype={'CHROM':'int16','POS':'int32','EA':'int8','OA':'int8','ALT':'int8','EAF':'float32','BETA':'float32','SE':'float32',
               'TSTAT':'float32','LP':'float32','VIF':'float32','nobs':'int32','QS':'float32'})
traits=['sbp','dbp','icd_hypertension','21021_pulse_wave_arterial_stiffness_index','4194_pulse_rate']
D={t:load(t) for t in traits}
LEAD=(12,2469497)
P('Lead variant chr12:2,469,497 (GRCh37) across traits:')
rows=[]
for t in traits:
    d=D[t]; r=d[(d.CHROM==LEAD[0])&(d.POS==LEAD[1])].iloc[0]
    rows.append(dict(trait=t,EA=B[int(r.EA)-1],OA=B[int(r.OA)-1],EAF=r.EAF,BETA=r.BETA,SE=r.SE,P=10**(-r.LP),nobs=r.nobs,VIF=r.VIF,QS=r.QS))
lt=pd.DataFrame(rows); lt.to_csv(f'{OUT}/cacna1c_lead_variant_across_traits.csv',index=False); P(lt.to_string(index=False))
# CACNA1C locus (Ensembl 75 gene body +/-100kb) for the two extra traits
g=pd.read_sql("select gene_name,seq_name,seq_coord_system,gene_seq_start,gene_seq_end from gene where gene_biotype='protein_coding'",sqlite3.connect('/app/data/derived/bioconductor/EnsDb.Hsapiens.v75/inst/extdata/EnsDb.Hsapiens.v75.sqlite'))
row=g[g.gene_name=='CACNA1C'].iloc[0]
for t in traits[3:]:
    d=D[t]; m=d[(d.CHROM==12)&(d.POS>=row.gene_seq_start-100000)&(d.POS<=row.gene_seq_end+100000)&(d.EA>0)&(d.OA>0)&(np.minimum(d.EAF,1-d.EAF)>=0.01)]
    r=m.loc[m.LP.idxmax()]
    P(f'[{t}] CACNA1C +/-100kb: variants={len(m)}; minP={10**(-r.LP):.3g} at chr12:{int(r.POS)}; variants P<5e-8: {int((m.LP>7.301).sum())}; P<1e-5: {int((m.LP>5).sum())}')
# variance accounted for (trait units^2); scale of trait undocumented
for t in ['sbp','dbp','icd_hypertension']:
    d=D[t]; lead=pd.read_csv(f'{OUT}/gws_lead_loci_{t}.csv')
    tot=(2*lead.EAF*(1-lead.EAF)*lead.BETA**2)
    r=d[(d.CHROM==LEAD[0])&(d.POS==LEAD[1])].iloc[0]; v=2*r.EAF*(1-r.EAF)*r.BETA**2
    P(f'[{t}] lead-variant 2f(1-f)BETA^2 = {v:.3e} trait-units^2; sum over {len(lead)} distance-clumped GWS loci = {tot.sum():.4f}; '
      f'lead share of that sum = {100*v/tot.sum():.2f}%; median |BETA| of GWS leads = {lead.BETA.abs().median():.4f}, 95th pct = {lead.BETA.abs().quantile(.95):.4f}')
# neighbouring genes of the lead (gene bodies within 1 Mb)
near=g[(g.seq_name.astype(str)=='12')&(g.gene_seq_end>=LEAD[1]-1_000_000)&(g.gene_seq_start<=LEAD[1]+1_000_000)].copy()
gl=pd.read_csv(f'{OUT}/gene_level_all_genes_dbp.csv').groupby('gene').min()
near['dbp_minP']=near.gene_name.map(gl.minP); near['dbp_rank']=near.gene_name.map(gl.rank_minP)
near['dist_to_lead_kb']=((near.gene_seq_start-LEAD[1]).clip(lower=0)+(LEAD[1]-near.gene_seq_end).clip(lower=0))//1000
near=near.sort_values('dbp_minP'); near.to_csv(f'{OUT}/cacna1c_neighbourhood_genes_dbp.csv',index=False)
P('\nProtein-coding genes within 1 Mb of the lead variant (GRCh37) with DBP gene-level minP:'); P(near[['gene_name','gene_seq_start','gene_seq_end','dist_to_lead_kb','dbp_minP','dbp_rank']].to_string(index=False))
# overlap with lead: is the lead intronic to CACNA1C?
c=sqlite3.connect('/app/data/derived/bioconductor/EnsDb.Hsapiens.v75/inst/extdata/EnsDb.Hsapiens.v75.sqlite')
ex=pd.read_sql("select e.exon_seq_start,e.exon_seq_end from tx2exon t join exon e on t.exon_id=e.exon_id where t.tx_id='ENST00000347598'",c)
inex=((ex.exon_seq_start<=LEAD[1])&(ex.exon_seq_end>=LEAD[1])).any()
P(f'\nlead variant lies within CACNA1C gene body: {bool(row.gene_seq_start<=LEAD[1]<=row.gene_seq_end)}; within an exon of ENST00000347598: {bool(inex)} (i.e. intronic: {not bool(inex)})')
# ---- figures
d=D['dbp']; m=d[(d.CHROM==12)&(d.POS>=row.gene_seq_start-100000)&(d.POS<=row.gene_seq_end+100000)&(np.minimum(d.EAF,1-d.EAF)>=0.01)]
s=D['sbp']; ms=s[(s.CHROM==12)&(s.POS>=row.gene_seq_start-100000)&(s.POS<=row.gene_seq_end+100000)]
fig,ax=plt.subplots(2,1,figsize=(9,6.5),sharex=True)
for a,dd,title in zip(ax,[ms,m],['Systolic blood pressure','Diastolic blood pressure']):
    x=dd.POS/1e6; y=dd.LP
    a.scatter(x,y,s=6,c='#555555'); a.axhline(7.301,ls='--',lw=0.8,c='r'); a.set_ylabel('-log10 P'); a.set_title(title)
    i=dd.LP.idxmax(); a.annotate(f'rs4765675  P={10**(-dd.LP[i]):.2g}',xy=(dd.POS[i]/1e6,dd.LP[i]),xytext=(dd.POS[i]/1e6+0.05,dd.LP[i]+1.2),fontsize=8,arrowprops=dict(arrowstyle='-',lw=0.6))
    for gg in near.itertuples():
        a.plot([gg.gene_seq_start/1e6,gg.gene_seq_end/1e6],[0.2,0.2],lw=3); a.text((gg.gene_seq_start+gg.gene_seq_end)/2e6,0.45,gg.gene_name,rotation=30,fontsize=6,ha='left')
ax[1].set_xlabel('chr12 position (GRCh37, Mb)'); fig.tight_layout(); fig.savefig(f'{FIG}/cacna1c_locus_sbp_dbp.png',dpi=150)
# effect-size distribution of GWS leads with CACNA1C lead marked
fig,axs=plt.subplots(1,3,figsize=(12,3.6))
for a,t in zip(axs,['sbp','dbp','icd_hypertension']):
    lead=pd.read_csv(f'{OUT}/gws_lead_loci_{t}.csv'); r=lt[lt.trait==t].iloc[0]
    a.hist(lead.BETA.abs(),bins=40,color='#888888'); a.axvline(abs(r.BETA),c='r',label=f'CACNA1C lead (|B|={abs(r.BETA):.4f})')
    a.set_title(f'{t}: {len(lead)} GWS loci (1-Mb clumped)'); a.set_xlabel('|BETA| of lead variant (trait units)'); a.legend(fontsize=7)
fig.tight_layout(); fig.savefig(f'{FIG}/gws_lead_effect_sizes.png',dpi=150)
P('\nfigures written')
