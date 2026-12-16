import json,gzip,io,re
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
OUT='/app/analysis/tables'
logf=open('/app/analysis/logs/final_stats.log','w')
def log(*x):s=' '.join(str(z) for z in x);print(s);logf.write(s+'\n');logf.flush()
def bh(p):return multipletests(np.asarray(p,float),method='fdr_bh')[1]
# GSE254742 replicate mapping evidence: columns 1..6 and 7..12 are paired replicates
x=pd.read_excel('/app/data/raw/GSE254742_raw_counts.xlsx').set_index('Entrez Gene ID');L=np.log2(x+1);keep=x.max(1)>=10;L=L.loc[keep]
C=np.corrcoef(L.T)
pairs=[C[i,i+6] for i in range(6)]
log('### GSE254742 replicate map validation');log('mean correlation each col with col+6',float(np.mean(pairs)),'range',float(min(pairs)),float(max(pairs)),'other-pair mean',float(np.mean([C[i,j] for i in range(12) for j in range(12) if i!=j and not (j==i+6 or i==j+6)])))
# MAPT dose and replicate interaction by exact values
dose=np.tile([0,10,25,50,75,100],2).astype(float);rep=np.repeat([0,1],6).astype(float);j=list(L.index).index(4137); y=L.iloc[j].values
X=np.column_stack([np.ones(12),rep,dose]);fit=np.linalg.lstsq(X,y,rcond=None)[0];res=y-X@fit;se=np.sqrt((res**2).sum()/(12-3))*np.sqrt(np.linalg.inv(X.T@X)[2,2]);t=fit[2]/se;p=2*stats.t.sf(abs(t),9)
log('MAPT log2 linear dose slope',fit[2],'t',t,'p',p,'means',[float(y[dose==d].mean()) for d in [0,10,25,50,75,100]])
# GSE318560 result save table
d=pd.read_csv('/app/data/raw/GSE318560_raw_counts_matrix.txt.gz',sep='\t',index_col=0)
with gzip.open('/app/data/raw/GSE318560_series_matrix.txt.gz','rt') as h:ls=h.readlines()
titles=next([x.strip('"') for x in l.rstrip().split('\t')[1:]] for l in ls if l.startswith('!Sample_title'))
def row(sub):return next([x.strip('"') for x in l.rstrip().split('\t')[1:]] for l in ls if l.startswith('!Sample_characteristics_ch1') and sub in l)
titles2=[x.split(',')[0] for x in titles];dx=row('disease state:');sex=row('Sex:');age=row('age:');m=pd.DataFrame({'id':titles2,'dx':dx,'sex':sex,'age':age}).set_index('id').loc[d.columns]
counts=d.T.values.astype(float);Lg=np.log2(counts/counts.sum(1,keepdims=True)*1e6+1);ad=(m.dx=="disease state: Alzheimer's disease").astype(float).values;ct=(m.dx=='disease state: Non-demented').astype(float).values;keep=(ad+ct)==1
X=np.column_stack([np.ones(keep.sum()),ad[keep],(m.sex[keep]=='Sex: Male').astype(float),m.age[keep].str.extract(r'(\d+)').astype(float).values.ravel()]);B=np.linalg.lstsq(X,Lg[keep],rcond=None)[0];res=Lg[keep]-X@B;df=keep.sum()-X.shape[1];se=np.sqrt((res**2).sum(0)/df)*np.sqrt(np.linalg.inv(X.T@X)[1,1]);tt=B[1]/se;p2=2*stats.t.sf(abs(tt),df);q2=bh(p2);j=np.where(d.index=='MAPT')[0][0]
log('### GSE318560 hippocampus AD vs control adjusted age+sex');log('n',int(keep.sum()),'AD',int(ad[keep].sum()),'CTL',int(ct[keep].sum()),'MAPT beta',B[1,j],'t',tt[j],'p',p2[j],'q',q2[j],'mean_AD',Lg[keep,][ad[keep]==1,j].mean(),'mean_CTL',Lg[keep,][ad[keep]==0,j].mean(),'rank',sum(abs(tt)>abs(tt[j]))+1,'of',len(tt))
pd.DataFrame({'gene':d.index,'beta_AD':B[1],'t':tt,'p':p2,'fdr':q2}).to_csv(OUT+'/GSE318560_AD_vs_CTRL.csv',index=False)
# GSE106241 save exact
# GSE254742 save mapping and model results annotate top genes from NCBI? Table already has Entrez.
# PubChem summary selective stats saved raw; log identifiers
jpub=json.load(open('/app/data/raw/pubchem_sildenafil.json'));prop=jpub['PropertyTable']['Properties'][0];log('### PubChem sildenafil identity',prop)
rows=json.load(open('/app/data/raw/pubchem_sildenafil_assaysummary.json'))['Table']['Row'];cols=json.load(open('/app/data/raw/pubchem_sildenafil_assaysummary.json'))['Table']['Columns']['Column'];dd=pd.DataFrame([r['Cell'] for r in rows],columns=cols)
tau=dd[(dd['Target GeneID'].astype(str)=='4137')|(dd['Activity Value [uM]'].astype(str).str.contains('tau',case=False))|dd['Assay Name'].str.contains('Tau Fibril',case=False)]
log('PubChem assaysummary rows total',len(dd),'PDE5A gene8654 rows',int((dd['Target GeneID'].astype(str)=='8654').sum()),'PDE5A Active',int(((dd['Target GeneID'].astype(str)=='8654')&(dd['Activity Outcome']=='Active')).sum()))
tau_good=dd[dd['Assay Name'].str.contains('Tau Fibril',case=False)]
log('Tau fibril assay rows for CID 135398744:');log(tau_good[['AID','SID','Activity Outcome','Target GeneID','Assay Name']].to_string(index=False))
# UniProt structure count etc
for f in ['P10636.json','O76074.json']:
 ju=json.load(open('/app/data/raw/'+f));pdb=[x for x in ju.get('uniProtKBCrossReferences',[]) if x.get('database')=='PDB'];log(f,'accession',ju['primaryAccession'],'len',ju['sequence']['length'],'PDB xrefs',len(pdb),'modified residues',sum(x['type']=='Modified residue' for x in ju.get('features',[])))
