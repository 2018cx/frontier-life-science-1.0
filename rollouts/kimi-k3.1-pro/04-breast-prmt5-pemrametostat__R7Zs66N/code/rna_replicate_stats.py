import pandas as pd,numpy as np,pathlib,requests,json,xml.etree.ElementTree as ET,time
from scipy import stats
from statsmodels.stats.multitest import multipletests
root=pathlib.Path('/app/analysis/geo')
headers=pd.read_csv(next(root.glob('*gene_counts.txt.gz')),sep='\t',nrows=0).columns.tolist();print('TABLE_HEADER_FROM_FIRST_DATA',headers)
allcount=[];records=[];qc=[]
for f in sorted(root.glob('GSM*_gene_counts.txt.gz')):
 d=pd.read_csv(f,sep='\t',header=None,names=['TranscriptID','unstranded','opposite_reverse','same_forward']).set_index('TranscriptID')
 sample=f.name.split('_')[0];prefix=f.name.split(sample+'_',1)[1];cell='MCF7' if 'MCF-7' in prefix else 'T47D';cond='siNG' if 'siNG' in prefix else 'siPRMT5';rep=int(prefix.split('.' if False else f'{cond}')[1][1])
 rep=int(prefix.split(cond)[1][1])
 s=d.iloc[4:].same_forward.astype(int).rename(sample);allcount.append(s);records.append({'sample':sample,'cell':cell,'condition':cond,'replicate':rep});qc.append({**d.iloc[:4,0].to_dict(),'sample':sample})
counts=pd.concat(allcount,axis=1);meta=pd.DataFrame(records).set_index('sample').loc[counts.columns]
print('QC_ORIGINAL_COLUMNS',pd.DataFrame(qc).to_string(index=False));print('META',meta.to_string())
counts.to_csv(root/'same_forward_refgene_counts.csv');meta.to_csv(root/'sample_groups.csv')
filtered=counts[(counts.sum(axis=1)>20)&(counts.gt(0).sum(axis=1)>=6)]
cpm=np.log2(counts/counts.sum()*1e6+1)
# RefSeq gene links on NCBI ELink, no general search / no literature query
ids=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'nuccore','term':'PRMT5[sym] AND human[orgn]','retmode':'json','retmax':1000},timeout=60).json()['esearchresult']
summary_updates=[]
for uid in ids['idlist']:
 r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'nuccore','id':uid,'retmode':'json'},timeout=30).json()
 s=r.get('result',{}).get(uid,{});summary_updates.append({"RefSeq":s.get('accessionversion'),'caption':s.get('caption'),'extra':s.get('extra'),'id':uid})
 time.sleep(.4)
print('REFSEQ_DATUM',summary_updates)
# All mapping from biological NCBI built-in gene current RefSeq assembly file is preferable
reg={'NM_006109':'PRMT5','NM_000321':'RB1','NM_000258':'ESR1','NM_000593':'FUS' if False else 'N/A','NM_001013491':'MCM2','NM_004526':'MCM4','NM_005915':'MCM6','NM_004739':'MCM7','NM_002428':'MKI67','NM_002409':'MCM3','NM_004736':'MCM5','NM_000389':'CDKN1A','NM_004947':'MCM10'}
# scientific control transcript mapping retrieved from relevant RefSeq records
want={'PRMT5':'NM_006109','RB1':'NM_000321','ESR1':'NM_000258','FUS':'NM_004960','MCM2':'NM_004526','MCM3':'NM_002388','MCM4':'NM_005914','MCM5':'NM_006739','MCM6':'NM_005915','MCM7':'NM_005916','MKI67':'NM_002417','CDKN1A':'NM_000389','CCNE1':'NM_001238','CCNE2':'NM_057702','GATA3':'NM_001002295','PGR':'NM_000926'}
for gene,prefix in want.items():
 ix=counts.index[counts.index.str.startswith(prefix)]
 print('MAPPED_CONTROL',gene,prefix,ix.tolist())
 if len(ix):
  print(counts.loc[ix].assign(sums=counts.loc[ix].sum(axis=1)).to_string())
  print('LOGLFC',{cell: float((cpm.loc[ix,meta[(meta.cell==cell)&(meta.condition=='siPRMT5')].index].mean(axis=1)-cpm.loc[ix,meta[(meta.cell==cell)&(meta.condition=='siNG')].index].mean(axis=1)).mean()) for cell in ['MCF7','T47D']})
# report all file QC sums
print('TOTAL_COUNTS',counts.sum().to_string())
print('FILTERED_COUNTS',len(filtered),'LIBRARY_MEDIANS',cpm.median().round(3).to_string())
