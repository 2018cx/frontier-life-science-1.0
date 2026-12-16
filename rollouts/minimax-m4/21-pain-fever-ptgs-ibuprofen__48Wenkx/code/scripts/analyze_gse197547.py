import glob,re
import numpy as np,pandas as pd
from scipy.io import mmread
base='/app/analysis/raw/geo/GSE197547'
markers={
 'neuronal':['Snap25','Syt1','Rbfox3','Elavl3','Elavl4'],
 'endothelial':['Pecam1','Vwf','Emcn','Kdr','Cdh5'],
 'microglia':['Ptprc','C1qa','C1qb','Tyrobp','Aif1'],
 'astrocyte':['Slc1a2','Aqp4','Gfap','Aldoc','Slc1a3'],
 'oligodendrocyte':['Mbp','Plp1','Mog','Mag','Mobb'],
 'opc':['Pdgfra','Cspg4','Olig1','Olig2','Tnr'],
 'pericyte':['Rgs5','Pdgfrb','Cspg4','Acta2','Mcamb'],
}
thermo=['Adcyap1','Bdnf','Qrfp','Brs3']
target=['Ptgs1','Ptgs2','Ptger1','Ptger2','Ptger3','Ptger4']
allg=sorted(set(sum(markers.values(),[])+thermo+target))
rows=[]
for cond in ['SAL','LPS']:
 pref=glob.glob(f'{base}/*_{cond}_')[0] if glob.glob(f'{base}/*_{cond}_') else None
 # explicit prefix from genes filename
 gf=glob.glob(f'{base}/*_{cond}_genes.tsv.gz')[0]; pref=gf[:-len('genes.tsv.gz')]
 feat=pd.read_csv(pref+'genes.tsv.gz',sep='\t',header=None,names=['gene_id','gene'])
 bar=pd.read_csv(pref+'barcodes.tsv.gz',sep='\t',header=None,names=['barcode'])['barcode'].astype(str).to_numpy()
 X=mmread(pref+'matrix.mtx.gz').tocsr(); assert X.shape==(len(feat),len(bar))
 lib=np.asarray(X.sum(axis=0)).ravel().astype(float)
 idx={g:np.where(feat.gene.to_numpy()==g)[0] for g in allg}
 print(cond,X.shape,'missing',[g for g,v in idx.items() if len(v)==0],flush=True)
 counts={g:np.asarray(X[idx[g][0],:].todense()).ravel() if len(idx[g]) else np.zeros(len(bar)) for g in allg}
 score=pd.DataFrame({typ:np.mean(np.vstack([counts[g]>0 for g in gs]),axis=0) for typ,gs in markers.items()})
 nd=pd.DataFrame({typ:np.sum(np.vstack([counts[g]>0 for g in gs]),axis=0) for typ,gs in markers.items()})
 best=score.idxmax(axis=1).to_numpy(); maxn=nd.max(axis=1).to_numpy(); tied=nd.eq(nd.max(axis=1),axis=0).sum(axis=1).to_numpy()>1
 ct=np.where((maxn>=2)&~tied,best,'ambiguous')
 for i,b in enumerate(bar):
  r={'condition':'saline' if cond=='SAL' else 'LPS','barcode':b,'library_size':lib[i],'cell_type':ct[i]}
  for g in target+thermo: r[g]=int(counts[g][i])
  rows.append(r)
df=pd.DataFrame(rows)
df.to_csv('/app/analysis/out/gse197547_marker_classified_nuclei.csv.gz',index=False,compression='gzip')
pb=[]
for (cond,ct),sub in df.groupby(['condition','cell_type']):
 r={'condition':cond,'cell_type':ct,'n_nuclei':len(sub),'library_size_sum':sub.library_size.sum()}
 for g in target:
  r[f'{g}_detected_fraction']=(sub[g]>0).mean(); r[f'{g}_cpm']=1e6*sub[g].sum()/sub.library_size.sum()
 pb.append(r)
pb=pd.DataFrame(pb).sort_values(['cell_type','condition']); pb.to_csv('/app/analysis/out/gse197547_celltype_pseudobulk.csv',index=False)
print('\nCELL TYPE COUNTS'); print(df.groupby(['condition','cell_type']).size().to_string())
print('\nTARGET PSEUDOBULK'); print(pb[['condition','cell_type','n_nuclei']+[f'{g}_detected_fraction' for g in target]+[f'{g}_cpm' for g in target]].to_string(index=False,float_format=lambda x:f'{x:.4g}'))
# Ptger3 localization among neuronal nuclei and thermoregulatory-marker groups.
neu=df[df.cell_type=='neuronal'].copy()
rows=[]
groups={'all_neuronal':neu.index}
for g in thermo: groups[f'{g}_positive']=neu.index[neu[g]>0]
for name,idx in groups.items():
 sub=df.loc[idx]
 rows.append({'group':name,'condition':'pooled','n_nuclei':len(sub),'Ptger3_detected_fraction':(sub.Ptger3>0).mean(),'Ptger3_cpm':1e6*sub.Ptger3.sum()/sub.library_size.sum(),'Ptgs2_detected_fraction':(sub.Ptgs2>0).mean()})
loc=pd.DataFrame(rows); loc.to_csv('/app/analysis/out/gse197547_ptger3_neuronal_localization.csv',index=False)
print('\nPTGER3 LOCALIZATION'); print(loc.to_string(index=False,float_format=lambda x:f'{x:.4g}'))
