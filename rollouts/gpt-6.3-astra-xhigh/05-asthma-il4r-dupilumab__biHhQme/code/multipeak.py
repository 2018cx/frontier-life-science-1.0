from regional import *
import json
G,p=kg();fin=G[p=='FIN'];uk=G[p!='FIN'];a='16:27344903:G:A';b='16:27358181:A:G';iv='16:27333888:CT:C';iq='16:27337847:C:T';i75='16:27344882:A:G';common='16:27345346:T:G';rng=np.random.default_rng(705)
for f in ['vepAG.json','vepI.json','vep3.json']:
 x=json.load(open(base/f))[0];print(x['start'],x['allele_string'],[(z.get('amino_acids'),z.get('protein_start'),z['consequence_terms']) for z in x['transcript_consequences'] if z['transcript_id']=='ENST00000395762'])
for f in base.glob('ENST*.json'):
 d=json.load(open(f));print(d['id'],d['Parent'],d['biotype'],d.get('Translation',{}).get('length'))
for n in [273,358]:
 q=pd.read_table(f'tables/QTD000{n}.cc.tsv',skiprows=3,names='id chr pos ref alt variant n maf p b s t ac an r2 obj gene tpm rs'.split());q=q[q.id=='ENST00000563886'].drop_duplicates(K);q.index=vk(q);print(n,q.loc[b,['rs','b','s','p','maf']].to_dict())
 for tr in [traits[0],traits[3],'icd10-J45-both_sexes','categorical-20002-both_sexes-1111']:
  fg=tr in traits;g=pd.read_table('tables/'+tr+('.tsv' if fg else '.38.tsv'));g.index=vk(g);g['z']=g.beta/g.sebeta;LD=fin if fg else uk
  u=q.loc[q.index.intersection(g.index).intersection(G.columns)].copy();u=u[(u.maf>.01)&(g.loc[u.index].af_alt.between(.01,.99))&((g.loc[u.index].af_alt-u.ac/u.an).abs()<.20)]
  keys=[a,iv] if fg else [iv];w=u.index.union(keys);R=LD[w].apply(lambda s: (s-s.mean())/s.std());R=R.T@R[keys]/(len(LD)-1);keep=R[keys].abs().max(axis=1)<np.sqrt(.8);t=u.loc[u.index.intersection(keep[keep].index)];o=g.loc[t.index];A=R.loc[t.index,keys].to_numpy();B=np.linalg.inv(R.loc[keys,keys]);V=1-(A@B*A).sum(axis=1);assert min(V)>0
  Z=(o.z-A@B@g.z[keys].values)/np.sqrt(V);S=o.sebeta/np.sqrt(V);x=abf(Z*S,S,.2);y=abf(t.b,t.s,.15);pp=coloc(x,y);print('isoform',tr,len(o),x.idxmax(),'conditioned z rs3024655',Z.at[b],'H3/H4',pp[3:],coloc(x,y,1e-6)[4]);
  if n!=273:continue
  h=[iv,b,a] if fg else [iv,b];M=LD[h].values
  def joint(M):
   P=np.linalg.inv(np.corrcoef(M.T));return P@g.z[h].values/np.sqrt(P.diagonal())
  print(tr,h,'LD r^2',np.corrcoef(M.T)[0,1]**2,'joint z',joint(M));z=[]
  for k in range(1000):
   y=M[rng.integers(len(M),size=len(M))];
   if np.min(y.std(0))>0:z.append(joint(y))
  print('LD bootstrap 2.5%,97.5%',np.quantile(z,[.025,.975],axis=0))
