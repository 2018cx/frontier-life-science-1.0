from coloc import *
import pysam
from scipy.stats import norm
pnl=pd.read_csv(P/'integrated_call_samples_v3.20130502.ALL.panel',sep='\t');eur=pnl[pnl.super_pop=='EUR'];fin=eur['pop'].eq('FIN').to_numpy(); sels={'EUR':np.ones(len(eur),bool),'FIN':fin};
def K(a):return (a.pos,a.ref,a.alt)
G0s={i:fg(i) for i in [ends[0],ends[3]]}; qsets={i:qt(i) for i in eqids}; g0=G0s[ends[0]]; pool={K(x) for x in g0[g0.af_alt.between(.01,.99)].itertuples()}; rows={}
with pysam.VariantFile(str(P/'ref16.vcf.gz')) as f:
 samples=eur['sample'].tolist(); f.subset_samples(samples)
 for r in f:
  if any((r.pos,r.ref,alt) in pool for alt in r.alts):
   rr=np.array([r.samples[s]['GT'] for s in samples],float)
   if not np.isfinite(rr).all():continue
   for j,alt in enumerate(r.alts,1):
    k=(r.pos,r.ref,alt)
    if k in pool: rows[k]=(rr==j).sum(axis=1)

def residual(d,name,candidates):
 d=d.copy(); d['k']=[K(a) for a in d.itertuples()];d=d[d.k.isin(rows)].reset_index(drop=True)
 x=np.stack([rows[k][sels[name]] for k in d.k]); v=x.std(axis=1);d=d[v>0].reset_index(drop=True);x=x[v>0];x=(x-x.mean(axis=1)[:,None])/x.std(axis=1)[:,None]/np.sqrt(x.shape[1]); z=d.beta.to_numpy()/d.se.to_numpy(); leads=[d.index[d.rsid==l][0] for l in candidates];l=x[leads]; r=x@l.T; inv=np.linalg.inv(l@l.T);variance=1-np.sum((r@inv)*r,axis=1);keep=variance>.05; d=d[keep].copy();d['se']=d.se/np.sqrt(variance[keep]);d['beta']=(z-r@inv@z[leads])[keep]/np.sqrt(variance[keep])*d.se; d['pvalue']=2*norm.sf(abs(d.beta/d.se));return d
lead=K(next(g0[g0.rsid=='rs144651842'].itertuples()));out=[]; print('LD conditional peak matching',len(rows))
for qp,d in qsets.items():
 q=d[d.gene_id.str.split('.').str[0]==G]; b=merged(q,g0,250000); b['k']=[K(a) for a in b.itertuples()]; b=b[b.k.isin(rows)].copy();
 for w in ['FIN','EUR']:
  x=rows[lead][sels[w]];b['r2']=[np.corrcoef(rows[k][sels[w]],x)[0,1]**2 if rows[k][sels[w]].std()>0 else np.nan for k in b.k];print(qp,w,'lead-coverage',b.nlargest(2,'r2')[['rsid_g','r2','pvalue_q','pvalue_g']].to_dict('records'))
 for dr,g in G0s.items():
  for w in ['FIN','EUR']:
   for control in [['rs144651842'],['rs144651842','rs2283563']]:
    gg=residual(g,w,control);a=merged(q,gg,250000);i=a.pvalue_g.idxmin();x=abf(a.beta_q,a.se_q,.15**2);y=abf(a.beta_g,a.se_g,.2**2);hh=coloc(x,y)
    out.append([qp,dr,w,','.join(control),len(a),a.loc[i,'rsid_g'],a.loc[i,'pvalue_g'],a.loc[i,'pvalue_q'],*hh]);
df=pd.DataFrame(out,columns=['QTL','GWAS','LD','condition_on','N','disease_lead','disease_p','qtl_p', 'H0','H1','H2','H3','H4']); df.to_csv(T/'conditional_coloc.tsv',sep='\t',index=False);print(df.round({'H2':4,'H3':4,'H4':4}).to_string(index=False))
