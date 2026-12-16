import pandas as pd, numpy as np, json, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy import stats
R='/app/data/raw'; T='/app/analysis/tables'; F='/app/analysis/figures'
res=json.load(open(T+'/mr_coloc_results.json')); cv=json.load(open(T+'/finngen_psoriasis_tyk2_variants.json'))
cols=['#chrom','pos','ref','alt','rsids','nearest_genes','pval','mlogp','beta','sebeta','af_alt']
fg=pd.read_csv(R+'/finngen/R12_L12_PSORIASIS_chr19_9.3-11.0Mb.tsv',sep='\t',header=None,names=cols+['c1','c2'],usecols=cols)
fg['rsids']=fg.rsids.astype(str).str.split(',').str[0]
eq=pd.read_csv(R+'/eqtlgen/eqtlgen_tyk2_cis.tsv',sep='\t'); eq=eq[eq.GeneSymbol=='TYK2']
eq['p']=2*stats.norm.sf(eq.Zscore.abs()); eq['mlogp']=-np.log10(eq.p)
inst={i['snp']:i for i in res['instruments']}
fig,ax=plt.subplots(2,1,figsize=(8,6),sharex=True)
tyk2=(10350529,10380676)
ax[0].scatter(fg.pos/1e6,-np.log10(fg.pval),s=6,c='#999999')
for rs,aa in [('rs34536443','P1104A'),('rs2304256','V362F'),('rs12720356','I684S')]:
    r=fg[fg.rsids==rs].iloc[0]; ax[0].scatter([r.pos/1e6],[-np.log10(r.pval)],s=60,c='#c0392b',zorder=3); ax[0].annotate('%s\nOR=%.2f'%(aa,np.exp(r.beta)),(r.pos/1e6,-np.log10(r.pval)),textcoords='offset points',xytext=(8,-4),fontsize=8)
ax[0].axvspan(tyk2[0]/1e6,tyk2[1]/1e6,color='#f1c40f',alpha=0.3); ax[0].text(np.mean(tyk2)/1e6,ax[0].get_ylim()[1]*0.95,'TYK2',ha='center',fontsize=9)
ax[0].set_ylabel('psoriasis -log10 p (FinnGen R12)'); ax[0].axhline(-np.log10(5e-8),ls=':',c='k',lw=0.8)
# eQTL panel with harmonised sign: use FinnGen alt allele orientation
m=eq.set_index('SNP').join(fg.set_index('rsids')[['alt','ref']],how='inner')
m['z']=np.where(m.AssessedAllele==m.alt,m.Zscore,-m.Zscore)
sc=ax[1].scatter(m.SNPPos/1e6,-np.sign(m.z)*np.log10(m.p),s=6,c=np.where(m.z>0,'#2980b9','#e67e22'))
ax[1].axhline(0,c='k',lw=0.5); ax[1].set_ylabel('TYK2 blood eQTL signed -log10 p\n(+ = alt allele raises expression)'); ax[1].set_xlabel('chr19 position (Mb); upper panel GRCh38, lower panel GRCh37')
for s,i in inst.items():
    ax[1].annotate(s,(i['pos_grch37']/1e6,np.sign(i['z_eq'])*-np.log10(i['p_eq'])),textcoords='offset points',xytext=(5,0),fontsize=7)
plt.tight_layout(); plt.savefig(F+'/fig1_tyk2_locus.png',dpi=150); plt.close()
# forest plot
fig,ax=plt.subplots(figsize=(7,3.8))
ys=[]
for k,key in enumerate(['MR_finnGen','MR_GCST90472771']):
    col=['#2980b9','#27ae60'][k]
    m=res[key]; n=int(m["k"])
    for j in range(n):
        y=k*1.2+ (n-j)*0.18
        ax.errorbar(m['wald'][j],y,xerr=1.96*m['wald_se'][j],fmt='o',c=col,ms=4,alpha=0.6,lw=1)
    ax.errorbar(m['ivw'],k*1.2-0.15,xerr=1.96*m['ivw_se'],fmt='D',c=col,ms=8,lw=2,capsize=3,label='%s IVW=%.2f (SE %.2f)'%('FinnGen R12' if k==0 else 'GCST90472771',m['ivw'],m['ivw_se']))
    ax.text(0.02,y-0.3,'',transform=ax.transData)
ax.axvline(0,c='k',lw=0.8); ax.set_yticks([]); ax.set_xlabel('log OR psoriasis per 1-SD higher TYK2 blood expression\n(circles: single-SNP Wald ratios; diamonds: IVW with 95% CI)',fontsize=9)
ax.legend(loc='lower left',fontsize=8); plt.tight_layout(); plt.savefig(F+'/fig2_mr_forest.png',dpi=150)
print('figures written')
