import numpy as np, pandas as pd
G='/app/analysis/gwas'
eq=pd.read_csv(f'{G}/eqtl_windows_all.tsv',sep='\t',dtype={'chromosome':str})
fg=pd.read_csv(f'{G}/finngen_windows.tsv',sep='\t',dtype={'chrom':str})
uk=pd.read_csv(f'{G}/ukb_windows.tsv',sep='\t',dtype={'chromosome':str})
me=pd.read_csv(f'{G}/me_windows.tsv',sep='\t',dtype={'chromosome':str})

def wakefield_labf(beta, se, W):
    V=se**2; r=W/(V+W); z=beta/se
    return 0.5*np.log(1-r)+0.5*z*z*r

def coloc(l1, l2, p1=1e-4, p2=1e-4, p12=1e-5):
    l1=np.asarray(l1); l2=np.asarray(l2)
    m=max(np.r_[l1,l2,0].max(),0.0)
    e1=np.exp(l1-m); e2=np.exp(l2-m); e12=np.exp(l1+l2-2*m)
    s1=e1.sum(); s2=e2.sum(); s12=e12.sum()
    logs={'H0':0.0,'H1':np.log(p1)+np.log(s1)+m,'H2':np.log(p2)+np.log(s2)+m,
          'H3':np.log(p1*p2)+np.log(max(s1*s2-s12,1e-300))+2*m,'H4':np.log(p12)+np.log(s12)+2*m}
    mx=max(logs.values()); pp={k:float(np.exp(v-mx)) for k,v in logs.items()}
    Z=sum(pp.values()); pp={k:v/Z for k,v in pp.items()}
    snp_pp=e12/s12
    return pp, float(snp_pp.max()), int(np.argmax(snp_pp))

art=eq[(eq.tissue=='artery_aorta')&(eq.molecular_trait_id=='ENSG00000064989')].copy()
art['N']=art['an']/2
sdy_est=np.median(art['se']*np.sqrt(2*art['maf']*(1-art['maf'])*art['N']))
print(f'sdY estimate: {sdy_est:.4f}; n eQTL variants={len(art)}')
Wq=(0.15*sdy_est)**2; Wg=0.15**2
def vkey(c,p,a1,a2): return c.astype(str)+':'+p.astype(str)+':'+a1.astype(str)+':'+a2.astype(str)
art['k1']=vkey(art.chromosome,art.position,art.ref,art.alt)
art['k2']=vkey(art.chromosome,art.position,art.alt,art.ref)

def align(gwas, c, pos, a1, a2, beta, se, name):
    g=gwas[gwas.locus=='CALCRL'].copy().rename(columns={beta:'g_beta_in',se:'g_se_in'})
    pcol=[x for x in g.columns if 'pval' in x or 'p_value' in x][0]
    g['gk']=vkey(g[c].astype(str),g[pos],g[a1],g[a2])
    m=art.merge(g,left_on='k1',right_on='gk').copy(); m['g_beta']=m.g_beta_in; m['g_p']=m[pcol]
    ms=art.merge(g,left_on='k2',right_on='gk').copy(); ms['g_beta']=-ms.g_beta_in; ms['g_p']=ms[pcol]
    allm=pd.concat([m,ms],ignore_index=True).drop_duplicates(subset='variant')
    allm=allm[(allm.g_se_in>0)&(allm.se>0)&np.isfinite(allm.g_beta)]
    l1=wakefield_labf(allm.beta.values, allm.se.values, Wq)
    l2=wakefield_labf(allm.g_beta.values, allm.g_se_in.values, Wg)
    pp,top,idx=coloc(l1,l2)
    lead=allm.iloc[idx]
    rs=lead.get('rsid', lead.get('rsid_x', lead.get('rs_id','?')))
    print(f'\n=== {name}: {len(allm)} shared variants ===')
    print('PP.H0=%.4f H1=%.4f H2=%.4f H3=%.4f H4=%.4f'%(pp['H0'],pp['H1'],pp['H2'],pp['H3'],pp['H4']))
    print(f'top SNP.PP.H4={top:.3f} at {rs} pos {lead.position} (eQTL p={lead.pvalue:.1e}, GWAS p={lead.g_p:.2e})')
    return dict(pair=name,n_shared=len(allm),**{k:round(v,5) for k,v in pp.items()},
                top_snp_pp=round(top,4),top_rsid=str(rs),top_pos=int(lead.position))

res=[]
res.append(align(fg,'chrom','pos','ref','alt','beta','sebeta','CALCRL_eQTL_vs_FinnGen'))
res.append(align(uk,'chromosome','base_pair_location','other_allele','effect_allele','beta','standard_error','CALCRL_eQTL_vs_UKB'))
res.append(align(me,'chromosome','base_pair_location','other_allele','effect_allele','beta','se','CALCRL_eQTL_vs_multiethnic'))
l1=wakefield_labf(art.beta.values, art.se.values, Wq)
pp,top,idx=coloc(l1,l1)
print('\n=== control: artery-aorta eQTL vs itself (expect PP.H4~1) ===')
print('PP:',{k:round(v,5) for k,v in pp.items()})
res.append(dict(pair='control_eQTL_self',n_shared=len(art),**{k:round(v,5) for k,v in pp.items()},
                top_snp_pp=round(top,4),top_rsid=str(art.iloc[idx]['rsid']),top_pos=int(art.iloc[idx].position)))
pd.DataFrame(res).to_csv(f'{G}/coloc_calcrl.tsv',sep='\t',index=False)
print('\nsaved coloc_calcrl.tsv')
