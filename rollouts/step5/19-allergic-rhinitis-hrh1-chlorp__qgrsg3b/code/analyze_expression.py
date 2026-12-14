import pandas as pd, numpy as np, json
from pathlib import Path
out=Path('/app/analysis'); out.mkdir(exist_ok=True)

def cpm_table(counts, units):
    lib=counts.sum(axis=0)
    cpm=counts.div(lib.replace(0,np.nan),axis=1)*1e6
    return cpm,lib

# GSE261706 donor x celltype pseudobulk raw counts
counts=pd.read_csv(out/'GSE261706_pseudobulk2_counts.csv',index_col=0)
units=pd.read_csv(out/'GSE261706_pseudobulk2_units.csv').set_index('unit').loc[counts.columns]
cpm,lib=cpm_table(counts,units)
rows=[]
for ct in units.celltype.unique():
    cols=units.index[units.celltype==ct]
    for gene in ['HRH1','HDC','HRH2','HRH3','HRH4','PECAM1','VWF','KDR','CDH5','PLVAP','EMCN','EPCAM','KRT8','KRT18','COL1A1','DCN','PTPRC','LST1','FCN1','MS4A1','CD3D','CD3E','GNLY','NKG7','KIT','TPSAB2','MKI67']:
        if gene not in counts.index: continue
        raw=counts.loc[gene,cols]
        norm=cpm.loc[gene,cols]
        rows.append({'celltype':ct,'gene':gene,'donors':len(cols),'donors_detected':int((raw>0).sum()),'raw_total':float(raw.sum()),'cpm_mean':float(norm.mean()),'cpm_median':float(norm.median()),'log2cpm_mean':float(np.log2(norm+1).mean()),'library_size_mean':float(lib[cols].mean())})
res=pd.DataFrame(rows)
res.to_csv(out/'gse261706_gene_celltype_summary.csv',index=False)
# Detailed donor-level HRH1 and markers
focus=counts.loc[[g for g in ['HRH1','HDC','HRH2','HRH3','HRH4','PECAM1','VWF','KDR','CDH5','PLVAP','EMCN','EPCAM','KRT8','COL1A1','DCN','LST1','FCN1','KIT','TPSAB2'] if g in counts.index]].T
focus=units[['donor','group','celltype','n_cells']].join(focus)
focus=focus.join(cpm.loc[[g for g in focus.columns if g in cpm.index]].T.add_suffix('_cpm'))
focus.to_csv(out/'gse261706_donor_celltype_focus.csv')
# Marker validation: target celltype mean log2 CPM and max mean among selected other populations
markers={
 'Endothelial':['PECAM1','VWF','KDR','CDH5','PLVAP','EMCN'],
 'Epi_basal':['KRT5','KRT14','TP63'],
 'Epi_ciliated':['FOXJ1','PIFO','TUBB1'],
 'Epi_goblet':['MUC5AC','MUC5B','SCGB1A1'],
 'Epi_secretory':['SCGB1A1','SCGB3A1'],
 'Epi_ionocyte':['FOXI1','ATP6V1B1','CFTR'],
 'Epi_tuft':['POU2F3','IL25','CHAT'],
 'Fibroblast':['COL1A1','COL1A2','DCN','LUM'],
 'SMC_pericyte':['ACTA2','TAGLN','MYH11','RGS5'],
 'Mono_classical':['LST1','FCN1','S100A8','S100A9'],
 'Mast_basophil':['KIT','TPSAB2','MS4A2','CPA3'],
 'B_cell':['MS4A1','CD79A','CD79B','BANK1'],
 'CD4_T':['CD3D','CD3E','IL7R'],
 'CD8_T':['CD3D','CD3E','CD8A','CD8B'],
 'NK':['GNLY','NKG7','KLRD1','PRF1'],
 'Plasma':['MZB1','JCHAIN','SDC1'],
}
validation=[]
for ct,genes in markers.items():
    for gene in genes:
        if gene not in cpm.index: continue
        means=cpm.loc[gene].groupby(units.celltype).mean()
        others=means.drop(index=ct,errors='ignore')
        validation.append({'celltype':ct,'marker':gene,'mean_cpm':means.get(ct,np.nan),'max_other_celltype':others.idxmax() if len(others) else None,'max_other_mean_cpm':others.max() if len(others) else np.nan,'fold_vs_max_other':means.get(ct,np.nan)/others.max() if len(others) and others.max()>0 else np.nan})
pd.DataFrame(validation).to_csv(out/'gse261706_marker_validation.csv',index=False)

# Human nociceptor-like sensory neuron raw count matrix (cells x genes)
h=pd.read_csv(out/'count-matrix.csv',index_col=0)
libh=h.sum(axis=1); cpmh=h.div(libh,axis=0)*1e6
hgenes=['HRH1','HDC','HRH2','HRH3','HRH4','SCN10A','SCN11A','NTRK1','NTRK2','NTRK3','PRPH','SNAP25','TUBB3','TUBA1A','P2RX3','TRPV1','CALCA','NEFH','REEP5','PECAM1','VWF','KDR','EPCAM']
hrows=[]
for g in hgenes:
    if g not in h.columns: continue
    v=h[g]; n=cpmh[g]
    hrows.append({'gene':g,'cells':len(h),'cells_detected':int((v>0).sum()),'detection_fraction':float((v>0).mean()),'raw_total':int(v.sum()),'raw_median':float(v.median()),'raw_min':float(v.min()),'raw_max':float(v.max()),'cpm_mean':float(n.mean()),'cpm_median':float(n.median()),'log2cpm_mean':float(np.log2(n+1).mean()),'library_size_mean':float(libh.mean())})
pd.DataFrame(hrows).to_csv(out/'human_sensory_neuron_gene_summary.csv',index=False)
h[['HRH1','HDC','HRH2','HRH3','HRH4','SCN10A','SCN11A','NTRK1','PRPH','SNAP25','P2RX3','TRPV1','CALCA']].join(libh.rename('library_size')).join(cpmh[[g for g in ['HRH1','HDC','SCN10A','NTRK1','PRPH','SNAP25'] if g in cpmh]].add_suffix('_cpm')).to_csv(out/'human_sensory_neuron_focus.csv')
# percentile of HRH1 mean CPM among genes with nonzero expression
means=cpmh.mean(axis=0); means=means[means>0]
print('GSE261706 shape',counts.shape,'units',units.shape)
print('\nHRH1 by celltype:')
print(res[(res.gene=='HRH1')].sort_values('cpm_mean',ascending=False).to_string(index=False))
print('\nEndothelial marker and HRH1 detail:')
print(focus[focus.celltype=='Endothelial'].to_string(index=False))
print('\nHuman sensory neurons:')
print(pd.DataFrame(hrows).to_string(index=False))
print('\nHRH1 mean CPM percentile among expressed genes',float((means< cpmh['HRH1'].mean()).mean()),'of',len(means),'genes; mean CPM',cpmh['HRH1'].mean())

# Mouse OMP+ olfactory sensory neurons raw counts
m=pd.read_csv(out/'geneCounts_P3OMPcells.RAW.tsv',sep='\t',index_col=0)
msamples=m.columns[7:]
mg=m.assign(gene=m['gene'].astype(str)).set_index('gene')[msamples].astype(float)
libm=mg.sum(axis=0); cpmm=mg.div(libm,axis=1)*1e6
mrows=[]
for g in ['Hrh1','Hdc','Hrh2','Hrh3','Hrh4','Omp','Cnga2','Gnal','Adcy3','Snap25','Scn10a','Trpv1','Calca','Pecam1','Vwf','Kdr']:
    if g not in mg.index: continue
    v=mg.loc[g]; n=cpmm.loc[g]
    mrows.append({'gene':g,'cells':len(msamples),'cells_detected':int((v>0).sum()),'detection_fraction':float((v>0).mean()),'raw_total':float(v.sum()),'raw_median':float(v.median()),'raw_min':float(v.min()),'raw_max':float(v.max()),'cpm_mean':float(n.mean()),'cpm_median':float(n.median()),'log2cpm_mean':float(np.log2(n+1).mean()),'library_size_mean':float(libm.mean())})
pd.DataFrame(mrows).to_csv(out/'mouse_olfactory_neuron_gene_summary.csv',index=False)
print('\nMouse OMP+ olfactory sensory neurons:')
print(pd.DataFrame(mrows).to_string(index=False))
