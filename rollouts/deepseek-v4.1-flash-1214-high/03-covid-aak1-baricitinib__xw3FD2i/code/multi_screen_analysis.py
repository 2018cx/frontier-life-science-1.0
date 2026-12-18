import pandas as pd, numpy as np, gzip, tarfile, io, json, os

def score_raw(df, gene_col, control_cols, selected_cols, label, min_guides=3):
    cols=control_cols+selected_cols
    num=df[cols].apply(pd.to_numeric,errors='coerce').fillna(0)
    cpm=num.div(num.sum())*1e6
    x=pd.DataFrame({'Gene':df[gene_col].astype(str)}).join(cpm)
    med=x.groupby('Gene')[cols].median()
    med['n_guides']=x.groupby('Gene').size()
    cvals=np.log2((med[selected_cols].values+0.5)/(med[control_cols].mean(axis=1).values[:,None]+0.5))
    lfc=cvals.mean(axis=1)
    med['lfc_'+label]=lfc
    vals=lfc[med['n_guides']>=min_guides]
    med['z_'+label]=(lfc-np.median(vals))/(1.4826*np.median(np.abs(vals-np.median(vals))))
    med['rank_'+label]=pd.Series(lfc,index=med.index).rank(ascending=False,method='average')
    med['rank_pct_'+label]=med['rank_'+label]/len(med)
    return med.reset_index()

out=[]
# Daniloski GSE158298 files are guide_id_guid? two columns: guide and count
t=tarfile.open('/app/analysis/raw/GSE158298_RAW.tar')
frames={}
for m in t.getmembers():
 b=t.extractfile(m).read(); d=pd.read_csv(io.BytesIO(b),sep='\t',header=None,compression='gzip')
 # format guide ID includes gene after final underscore; GSE175666 had same GeCKO guides
 frames[m.name]=d
print('GSE158298 frame shapes',[(n,x.shape,x.head(2).values.tolist()) for n,x in frames.items()])
# Merge all 4 by guide key
names=list(frames)
df=frames[names[0]].rename(columns={0:'sgRNA',1:'plasmid'})
for n in names[1:]: df=df.merge(frames[n].rename(columns={0:'sgRNA',1:n.split('_',1)[1].replace('.txt.gz','')}),on='sgRNA',how='outer')
# derive gene symbol from GeCKO guide IDs like HGLibA_00001_A1BG -- the trailing gene token
df['Gene']=df['sgRNA'].str.extract(r'_([^_]+)$')[0]
# AAK1 guide IDs in GSE158298 may use non-HGLib naming; show matches
def _g(g):
    g=str(g).upper()
    if g=='AAK1': return 'AAK1'
    return g
df['Gene']=df['Gene'].map(_g)
# actually last token after underscore; regex ^.*_ is greedy -> gene suffix
pre=[c for c in df.columns if 'PreInfection' in c][0]
for c in [c for c in df.columns if c.startswith('SARS2')]:
 r=score_raw(df,'Gene',[pre,c], [c] if False else [],c) if False else None
# custom paired since only one control/selected each
for c in [x for x in df.columns if x.startswith('SARS2')]:
 num=df[[pre,c]].apply(pd.to_numeric,errors='coerce').fillna(0)
 cpm=num.div(num.sum())*1e6
 x=pd.DataFrame({'Gene':df.Gene}).join(cpm)
 med=x.groupby('Gene').median(); med['n_guides']=x.groupby('Gene').size()
 lfc=np.log2((med[c]+0.5)/(med[pre]+0.5))
 med['lfc_'+c]=lfc
 vals=lfc[med.n_guides>=3]
 med['z_'+c]=(lfc-np.median(vals))/(1.4826*np.median(np.abs(vals-np.median(vals))))
 med['rank_pct_'+c]=lfc.rank(ascending=False)/len(med)
 print('\nDaniloski',c,'libs',num.sum().to_dict())
 print(med.loc[med.index.isin(['AAK1','ACE2','TMPRSS2','VPS35','SNX27']),['n_guides','lfc_'+c,'z_'+c,'rank_pct_'+c]].to_string())
 out.append(med.reset_index().rename(columns={'Gene':'Gene'}))

# GSE162038 Poirier raw counts
p='/app/analysis/raw/GSE162038_all.count.txt.gz'; d=pd.read_csv(p,sep='\t')
sel=[c for c in d.columns if 'SARS-CoV2' in c]; ctrl=[c for c in d.columns if ('Day0' in c or 'Mock' in c)]
r=score_raw(d,'Gene',ctrl,sel,'GSE162038_SARS2')
print('\nGSE162038 selected',sel,'ctrl',ctrl)
print(r[r.Gene.isin(['AAK1','ACE2','TMPRSS2','VPS35'])][['Gene','n_guides','lfc_GSE162038_SARS2','z_GSE162038_SARS2','rank_pct_GSE162038_SARS2']].to_string(index=False))
out.append(r)

# GSE177537/GSE177543 HEK293T KO screens
for fn in ['GSE177537_hek_ko_1_reads.tsv.gz','GSE177543_hek_ko_2_reads.tsv.gz']:
 d=pd.read_csv('/app/analysis/raw/'+fn,sep='\t',compression='gzip')
 if 'GSE177537' in fn:
  ctrl=[c for c in d.columns if c.startswith('T0puro')]; sel=[c for c in d.columns if c.startswith('Cov-')]
 else:
  ctrl=[c for c in d.columns if c.startswith('BrT0puro')]; sel=[c for c in d.columns if c.startswith('BrCov-')]
 r=score_raw(d,'Gene',ctrl,sel,fn.split('_')[0])
 print('\n'+fn,d.shape,'selected',sel)
 print(r[r.Gene.isin(['AAK1','ACE2','TMPRSS2','VPS35'])][['Gene','n_guides','lfc_'+fn.split('_')[0],'z_'+fn.split('_')[0],'rank_pct_'+fn.split('_')[0]]].to_string(index=False))
 out.append(r)
for i,r in enumerate(out): r.to_csv(f'/app/analysis/out/multi_screen_{i}.csv',index=False)
