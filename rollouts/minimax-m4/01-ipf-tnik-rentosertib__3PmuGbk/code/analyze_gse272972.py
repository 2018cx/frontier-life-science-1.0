#!/usr/bin/env python3
"""Third independent 24 h TGF-beta fibroblast perturbation (GSE272972, CRISPR-control cells)."""
import glob,os,json
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
RAW='/app/data/raw/geo'; TAB='/app/analysis/tables'; LOG='/app/analysis/logs'
meta=pd.read_csv(f'{TAB}/GSE272972_samples.tsv',sep='\t').set_index('geo_accession')
meta['guide']=meta.title.str.extract(r'^(CRISPR control|RPTOR knock down|RICTOR knock down)')[0]
meta['treatment']=meta.title.str.extract(r'(TGF-β1 treatment|not treated)')[0].map({'TGF-β1 treatment':'TGFb1','not treated':'control'})
series={}
for sid in meta.index:
 f=glob.glob(f'{RAW}/GSE272972_extracted/{sid}_*.gz')[0]
 x=pd.read_csv(f,sep='\t'); x['Geneid']=x.Geneid.astype(str); series[sid]=x.set_index('Geneid').iloc[:,0]
counts=pd.DataFrame(series).T.loc[meta.index]
controls={'TNIK':'23043','COL1A1':'1277','COL1A2':'1278','COL3A1':'1281','ACTA2':'59','CCN2':'1490','FN1':'2335','POSTN':'10631','CTHRC1':'115908'}
m=meta[meta.guide=='CRISPR control'][['treatment']].copy(); c=counts.loc[m.index]
dds=DeseqDataSet(counts=c.astype(int),metadata=m,design='~ treatment',quiet=True,n_cpus=6); dds.deseq2()
ds=DeseqStats(dds,contrast=['treatment','TGFb1','control'],quiet=True,n_cpus=6); ds.summary(); res=ds.results_df
res.to_csv(f'{TAB}/GSE272972_CRISPRcontrol_TGFb1_vs_control_deseq2.csv.gz')
rows=[]
for sym,gid in controls.items():
 r=res.loc[gid]; rows.append(dict(gene_id=gid,symbol=sym,baseMean=r.baseMean,log2FoldChange=r.log2FoldChange,lfcSE=r.lfcSE,pvalue=r.pvalue,padj=r.padj))
out=pd.DataFrame(rows); out.to_csv(f'{TAB}/GSE272972_CRISPRcontrol_TGFb1_vs_control_target_controls.tsv',sep='\t',index=False)
t=out[out.symbol=='TNIK'].iloc[0]
summary=dict(label='GSE272972_CRISPRcontrol_TGFb1_vs_control',method='PyDESeq2',design='~ treatment',contrast=['treatment','TGFb1','control'],n_samples=len(m),n_genes=len(res),n_fdr05=int((res.padj<.05).sum()),gene_id=t.gene_id,baseMean=t.baseMean,log2FoldChange=t.log2FoldChange,lfcSE=t.lfcSE,pvalue=t.pvalue,padj=t.padj)
json.dump(summary,open(f'{LOG}/GSE272972_analysis_summary.json','w'),indent=1,default=lambda o:o.item() if hasattr(o,'item') else str(o))
print(json.dumps(summary,indent=1)); print(out.to_string(index=False))
