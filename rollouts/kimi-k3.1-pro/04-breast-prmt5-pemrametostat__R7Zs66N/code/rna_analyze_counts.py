import pandas as pd,numpy as np,pathlib,json,xml.etree.ElementTree as ET,requests,time
from scipy import stats
from statsmodels.stats.multitest import multipletests
root=pathlib.Path('/app/analysis/geo')
ids=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'nuccore','term':'Homo sapiens[Organism] AND (PRMT5[Gene Name] OR RB1[Gene Name] OR ESR1[Gene Name] OR FUS[Gene Name] OR MCM2[Gene Name] OR MCM3[Gene Name] OR MCM4[Gene Name] OR MCM5[Gene Name] OR MCM6[Gene Name] OR MCM7[Gene Name] OR MKI67[Gene Name] OR CDKN1A[Gene Name]) AND RefSeq[Filter]','retmode':'json','retmax':1000},timeout=90).json()['esearchresult'];
summary=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'nuccore','id':','.join(ids['idlist']),'retmode':'json'},timeout=90).json()['result']
candidates=[{'id':x,'accession':d.get('accessionversion'),'caption':d.get('caption'),'extra':d.get('extra'),'extra_genome':d.get('extra')} for x,d in summary.items() if x!='uids']
print('REFSEQ_CANDIDATES',json.dumps(candidates,indent=2));(root/'refseq_controls_metadata.json').write_text(json.dumps(candidates,indent=2))
allcount=[];metadata=[];qc=[]
for f in sorted(root.glob('GSM*_gene_counts.txt.gz')):
 d=pd.read_csv(f,sep='\t',header=None,names=['TranscriptID','unstranded','opposite_reverse','same_forward']).set_index('TranscriptID')
 sample=f.name.split('_')[0];prefix=f.name.split(sample+'_')[1]
 cell='MCF7' if 'MCF-7' in prefix else 'T47D';condition='siPRMT5' if 'siPRMT5' in prefix else 'siNG';rep=int(prefix.split(condition)[1][1])
 allcount.append(d.iloc[4:].same_forward.rename(sample));metadata.append({'sample':sample,'cell':cell,'condition':condition,'replicate':rep})
qc.append({'sample':sample,'N_unmapped':d.loc['N_unmapped','unstranded'],'N_multimapping':d.loc['N_multimapping','unstranded'],'N_noFeature':d.loc['N_noFeature','unstranded'],'N_ambiguous':d.loc['N_ambiguous','unstranded']})
counts=pd.concat(allcount,axis=1);meta=pd.DataFrame(metadata).set_index('sample').loc[counts.columns]
qc=pd.DataFrame(qc).set_index('sample');print('QC',qc.join(meta));print('META',meta.to_string())
assert counts.shape==(153726,12);assert counts.notna().all().all();assert (counts>=0).all().all();assert np.all(counts==counts.astype(int));assert len(meta)==12
cpm=np.log2(counts/counts.sum()*1e6+1)
counts.to_csv(root/'verified_same_forward_counts.csv.gz');meta.to_csv(root/'sample_groups.csv');qc.to_csv(root/'library_qc.csv')
ctrlids=set([x['accession'] for x in candidates])
seeds=['NM_000321','NM_000258','NM_004960','NM_004526','NM_002388','NM_005914','NM_006739','NM_005915','NM_005916','NM_002417','NM_000389','NM_001238','NM_057702','NM_001002295','NM_000926']
for gene,base in [('PRMT5','NM_006109'),('RB1','NM_000321'),('ESR1','NM_000258'),('FUS','NM_004960'),('MCM2','NM_004526'),('MCM3','NM_002388'),('MCM4','NM_005914'),('MCM5','NM_006739'),('MCM6','NM_005915'),('MCM7','NM_005916'),('MKI67','NM_002417'),('CDKN1A','NM_000389')]:
 ix=counts.index[counts.index.str.startswith(base)]
 if gene=='PRMT5' and len(ix)!=1:
  pr=[x for x in summary.values() if (x.get('caption')=='NM_006109' or (x.get('extra') or '').find('PRMT5')>=0)];print('PRMT5_SEARCH',json.dumps(pr));
  continue
 if len(ix):
  print('\nMARKER',gene,'transcripts',ix.tolist());print(counts.loc[ix].to_string());print('NORMALIZED_LOG2CPM',cpm.loc[ix].to_string())
  for cell in meta.cell.unique():
   a=meta[(meta.cell==cell)&(meta.condition=='siNG')].index;b=meta[(meta.cell==cell)&(meta.condition=='siPRMT5')].index
   print('LOG2CPM_DIFF',cell,(cpm.loc[ix,b].mean(axis=1)-cpm.loc[ix,a].mean(axis=1)).to_dict())
# outlier robustness / stratified Pearson correlations
print('SAMPLE_CORRELATIONS');print(cpm[filtered:=filtered if False else counts.index[counts.sum(axis=1)>10000]].corr().round(4).to_string())
print('LIBRARY_TOTALS',counts.sum().to_string())
