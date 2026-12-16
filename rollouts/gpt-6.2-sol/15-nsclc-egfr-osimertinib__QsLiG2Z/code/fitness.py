import pathlib,struct,zlib,pandas as pd,numpy as np,re,sys
from scipy.stats import mannwhitneyu,spearmanr
p=pathlib.Path('data/raw'); out=pathlib.Path('analysis/tables');
positive=set(pd.read_csv(p/'AchillesCommonEssentialControls.csv').Gene.str.split(' (',regex=False).str[0]); negative=set(pd.read_csv(p/'AchillesNonessentialControls.csv').Gene.str.split(' (',regex=False).str[0]); controls=['RPA3','PSMB2','A1BG','ABCG8','ACCSL']; print('fixed control membership', {x:('essential' if x in positive else 'nonessential' if x in negative else 'neither') for x in controls})
m=pd.read_csv(out/'cohort_24q4.tsv',sep='\t'); m0=pd.read_csv(p/'Model.csv').query('DepmapModelType=="LUAD" and ModelType=="Cell Line" and EngineeredModel.isna() and CulturedResistanceDrug.isna()',engine='python'); sp=pd.read_csv(p/'model_list_20261013.csv',usecols=['model_id','BROAD_ID','CCLE_ID','model_name']);
# Crosswalk by Broad ID. Some Broad IDs have multiple Sanger entries; keep only unambiguous links.
sx=sp.dropna(subset='BROAD_ID'); sx=sx[~sx.BROAD_ID.duplicated(keep=False)]; m=m.drop(columns='SangerModelID').merge(sx[['model_id','BROAD_ID']],left_on='ModelID',right_on='BROAD_ID',validate='one_to_one');
def analyze(dat,metric):
 print('metric',metric); a=dat.merge(m,on='model_id',validate='many_to_one');a.to_csv(out/f'fitness_{metric}_luad.tsv',sep='\t',index=False); rows=[]
 for s,x in a.groupby('source'):
  x=x.sort_values('ModelID').drop_duplicates('PatientID');w=x[x.group.eq('WT')]; print(s,'WT/mutant counts',x.group.value_counts().to_dict());print('mutant models\n',x.loc[x.group.ne('WT'),['CellLineName','group','calls','EGFR']+[c for c in controls if c in x]].round(3).to_string(index=False));print('WT EGFR sorted',x.loc[x.group.eq('WT'),['CellLineName','EGFR']].nsmallest(5,'EGFR').to_dict('records'))
  for g in ['ex19del','L858R','combined']:
   y=x[x.group.isin(['ex19del','L858R'] if g=='combined' else [g])];
   if y.empty or w.empty:continue
   for k in ['EGFR','KRAS','ERBB2']+controls:
    if k not in x:continue
    q=y[k].dropna(); v=w[k].dropna();
    if q.empty or v.empty:continue
    r=mannwhitneyu(q,v,alternative='less' if metric=='fold' else 'greater',method='exact' if len(set(q)|set(v))==len(q)+len(v) else 'asymptotic')
    prop=(1-r.statistic/(len(q)*len(v))) if metric=='fold' else r.statistic/(len(q)*len(v));rows.append([s,g,k,len(q),len(v),q.median(),v.median(),prop,r.pvalue]);
 f=pd.DataFrame(rows,columns='source group gene n_mut n_wt med_mut med_wt superiority p_one_sided'.split()); print(f.round(5).to_string(index=False)); f.to_csv(out/f'fitness_{metric}_contrasts.tsv',sep='\t',index=False)
 if metric=='fold':
  g=a.pivot(index='ModelID',columns='source',values='EGFR').dropna();print('Broad/Sanger matched EGFR: n',len(g),'rho',spearmanr(g.Broad,g.Sanger).statistic if len(g)>1 else None); print(g.join(m.set_index('ModelID')[['CellLineName','group']]).query('group!="WT"').round(3)); pr=pd.read_csv(out/'prism_luad_auc.tsv',sep='\t');pr=pr.query('name=="osimertinib"');
  for (s,t),q in a.merge(pr[['ModelID','screen_id','logauc']],on='ModelID').groupby(['source','screen_id']):
   q=q.sort_values('ModelID').drop_duplicates('PatientID');r=spearmanr(q.EGFR,q.logauc,nan_policy='omit');print('genetic/drug agreement',s,t,len(q),r)

def readmatrix(source):
 h=[next(source).decode().strip('\n\r').split('\t') for _ in range(5)]; a=pd.DataFrame({'model_name':h[0][3:],'model_id':h[1][3:],'source':h[2][3:],'qc':h[3][3:]}); assert h[4][:3]==['gene_id','symbol','ensembl_gene_id']; found={}
 for b in source:
  z=b.decode().rstrip('\r\n').split('\t');g=z[1] if len(z)>1 else ''
  if g in ['EGFR','KRAS','ERBB2']+controls:
   assert len(z)==len(a)+3
   found[g]=pd.to_numeric(pd.Series(z[3:]),errors='coerce')
 for g,s in found.items():a[g]=s
 return a[a.qc.str.upper().eq('TRUE')]
mode=sys.argv[1]
if mode=='fold':
 f=next(x for x in [p/'score_prefix',p/'Project_Score2_fitness_scores_Sanger_v2_Broad_21Q2_20250624.zip',p/'Project_Score2_fitness_scores_Sanger_v2_Broad_21Q2_20250624.zip.part'] if x.exists());
 with f.open('rb') as s:d=s.read(59144356)
 h=struct.unpack_from('<4s5H3L2H',d,0);u,v=h[-2:]; assert b'fold_change_values' in d[30:30+u];z=zlib.decompressobj(-15); x=z.decompress(d[30+u+v:]); print('fold ZIP compressed bytes read',len(d),'verified complete CRC',z.eof and zlib.crc32(x)==h[6]); import io; a=readmatrix(iter(io.BytesIO(x[:x.rfind(b'\n')+1])))
else:
 with (p/'sanger_binary.tsv').open('rb') as f:a=readmatrix(iter(f))
assert 'EGFR' in a.columns, 'EGFR row not yet downloaded';a.to_csv(out/f'fitness_{mode}_all_controls.tsv',sep='\t',index=False);analyze(a,mode)
