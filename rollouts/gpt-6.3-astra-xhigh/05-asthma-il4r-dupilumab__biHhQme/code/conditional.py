from regional import *
G,p=kg();fin=G[p=='FIN'];uk=G[p!='FIN'];a='16:27344903:G:A';b='16:27360103:T:C';iv='16:27333888:CT:C';iq='16:27337847:C:T';i75='16:27344882:A:G';common='16:27345346:T:G'
meta=pd.read_table(base/'cat7.tsv');m=meta[meta.dataset_id.isin([x.name.split('.')[0] for x in base.glob('QTD*.permuted.tsv.gz')])].copy();m['p_beta']=[pd.read_table(base/(q+'.permuted.tsv.gz')).set_index('molecular_trait_id').loc[gene,'p_beta'] for q in m.dataset_id];print(m[['dataset_id','sample_group','sample_size','p_beta']].to_string(index=False));print('threshold',.05/len(m))
for panel in [fin,uk]:
 print(len(panel),'AF',panel[[a,b,iv]].mean().values/2,'r2 vs instrument',panel[[iv,iq,i75,common,a,b]].corr()[iv].values**2,'r2 A82T with 27278081',panel[[a,'16:27278081:T:G']].corr().iloc[0,1]**2)
q=qtl(668);q=q[q.id.eq(gene)].copy();q.index=vk(q);print('eQTL',q.loc[[iv,iq,i75,b],['rs','b','s','p','maf','ac','an','r2']]);out=[]
for tr in traits[:4]+['icd10-J45-both_sexes','categorical-20002-both_sexes-1111']:
 isfg=tr in traits;g=pd.read_table('tables/'+tr+('.tsv' if isfg else '.38.tsv'));g.index=vk(g);g['z']=g.beta/g.sebeta;v=q.loc[q.index.intersection(g.index).intersection(G.columns)].copy();v=v[(v.maf>.01)&(g.loc[v.index].af_alt.between(.01,.99))&((g.loc[v.index].af_alt-v.ac/v.an).abs()<.20)]
 ivx=q.loc[iv];ivy=g.loc[iv];ratio=ivy.beta/ivx.b;sx=np.sqrt((ivy.sebeta/ivx.b)**2+(ivy.beta*ivx.s/ivx.b**2)**2);print(tr,'ratio',ratio,ratio-1.96*sx,ratio+1.96*sx,'exp',np.exp([ratio,ratio-1.96*sx,ratio+1.96*sx]))
 LD=fin if isfg else uk;xs=[[a],[a,b]] if isfg else [[b],[i75],[b,i75]]
 for keys in [[]]+xs:
  subs=v.index.union(keys).union([iv]);R=LD[subs].corrwith(LD[iv]).to_frame(iv);R=pd.concat([R]+[LD[subs].corrwith(LD[k]).to_frame(k) for k in keys],axis=1)
  if keys: keep=R[keys].abs().max(axis=1)<np.sqrt(.8)
  else:keep=R[iv].notna()
  t=v.loc[v.index.intersection(keep[keep].index)];o=g.loc[t.index];Z,S=o.z,o.sebeta
  if keys:
   A=R.loc[t.index,keys].to_numpy();B=np.linalg.inv(R.loc[keys,keys]);V=1-(A@B*A).sum(axis=1);assert min(V)>0
   Z=(o.z-A@B@g.z[keys].values)/np.sqrt(V);S=o.sebeta/np.sqrt(V)
  for test in ['all','SNP']:
   h=t.index if test=='all' else t.index[(t.ref.str.len()==1)&(t.alt.str.len()==1)];x=abf(Z[h]*S[h],S[h],.2);y=abf(t.b[h],t.s[h],.15);pp=coloc(x,y);out.append([tr,','.join(k.split(':')[1] for k in keys) or 'none',test,len(h),x.idxmax(),Z.at[iv],2*norm.sf(abs(Z.at[iv])),pp[1],pp[3],pp[4],coloc(x,y,1e-6)[4],coloc(x,y,1e-7)[4]])
  if len(keys)==2 or (keys==[b] and not isfg):
   top=(x+y).sort_values(ascending=False);print('top joint (SNP)',tr,[(i,round(vv,3)) for i,vv in np.exp(top-logsumexp(top)).head(3).items()])
d=pd.DataFrame(out,columns='trait adjust test n maxG zIV pIV H1 H3 H4 strict stricter'.split());d.to_csv('tables/conditional.tsv',sep='\t',index=False);print(d[d.test=='all'].to_string(index=False));print('SNP sensitivity',d[(d.test=='SNP')&(d.adjust=='none')][['trait','H4','strict']].to_string(index=False))
