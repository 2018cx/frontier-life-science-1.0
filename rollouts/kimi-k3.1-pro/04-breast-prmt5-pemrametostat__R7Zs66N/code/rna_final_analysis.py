import pandas as pd,numpy as np,requests,pathlib,xml.etree.ElementTree as ET,json
from scipy.stats import ttest_ind,mannwhitneyu,norm,pearsonr
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm
root=pathlib.Path('/app/analysis/geo')
# stable gene-specified mapping from NCBI gene XML, not name summaries
genes={'PRMT5':10419,'RB1':5925,'ESR1':2099,'FUS':2521,'MCM2':4171,'MCM3':4172,'MCM4':4173,'MCM5':4174,'MCM6':4175,'MCM7':4176,'MKI67':4288,'CDKN1A':1026}
gsmap={}
for gene,id in genes.items():
 p=root/f'ncbi_{id}.json'
 if not p.exists():
  z=requests.get(f'https://api.ncbi.nlm.nih.gov/gene/v1/genes/{id}',timeout=45);z.raise_for_status();p.write_bytes(z.content)
 gsmap[gene]=id
xx=ET.parse(root/'ncbi_prmt5.xml').getroot()
accs=[]
for x in xx.iter('Gene-commentary'):
 t=x.find('Gene-commentary_type')
 if t is not None and t.attrib.get('value')=='mRNA':
  a=x.findtext('Gene-commentary_accession');v=x.findtext('Gene-commentary_version')
  if a and a.startswith('NM_') and v:accs.append(a+'.'+v)
print('PRMT5_NCBI_MRNA',sorted(set(accs)))
rows=[];metadata=[]
for f in sorted(root.glob('GSM*_gene_counts.txt.gz')):
 sample=f.name.split('_')[0];cell='MCF7' if 'MCF-7' in f.name else 'T47D';condition='siPRMT5' if 'siPRMT5' in f.name else 'siNG';rep=int(f.name.split(condition)[1][1])
 x=pd.read_csv(f,sep='\t',names=['ID','unstranded','opposite_reverse','same_forward'],header=None)
 assert len(x)==153730
 meta=x.iloc[:4].set_index('ID').unstranded.rename(sample)
 count=x.iloc[4:].set_index('ID').same_forward.astype(int).rename(sample)
 rows.append(count);metadata.append((sample,cell,condition,rep))
counts=pd.concat(rows,axis=1);meta=pd.DataFrame(metadata,columns=['sample','cell','condition','replicate']).set_index('sample').loc[counts.columns]
print('DIM',counts.shape,'ALLINTEGER',np.array_equal(counts.values,counts.values.astype(int)));print('METADATA',meta)
cpm=np.log2(counts/counts.sum()*1e6+1)
print('LIBRARIES',pd.DataFrame({'condition':meta.condition,'cell':meta.cell,'assigned_total':counts.sum(),'same_forward_zeros':(counts==0).sum(),'number_nonzero':(counts>0).sum(),'median_log2CPM':cpm.median()}).to_string())
counts.to_csv(root/'final_same_forward_counts.csv.gz');meta.to_csv(root/'sample_groups.csv')
for acc in sorted(set(accs)):
 if acc in counts.index:
  print('PRMT5_REFSEQ',acc,counts.loc[acc].to_dict())
  for cell in meta.cell.unique():
   ids0=meta[(meta.cell==cell)&(meta.condition=='siNG')].index;ids1=meta[(meta.cell==cell)&(meta.condition=='siPRMT5')].index
   lf=(cpm.loc[acc,ids1].mean()-cpm.loc[acc,ids0].mean());tt=ttest_ind(cpm.loc[acc,ids1],cpm.loc[acc,ids0],equal_var=False)
   print('KNOCKDOWN',cell,'ctrl_log2CPM',cpm.loc[acc,ids0].round(3).tolist(),'PRMT5_log2CPM',cpm.loc[acc,ids1].round(3).tolist(),'log2FC',round(lf,3),'Welch_p',tt.pvalue)
print('GENE_MAP',gsmap)
# current annotation gene accession mapping for covariates (no literary assertions)
markers={}
for gene,id in [(x,y) for x,y in gsmap.items() if x!='PRMT5']:
 r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi',params={'db':'gene','id':id,'retmode':'xml','page':'1'},timeout=60);r.raise_for_status();(root/f'ncbi_{id}.xml').write_bytes(r.content)
 rootxml=ET.fromstring(r.content);found=set()
 for y in rootxml.iter('Gene-commentary'):
  v=y.find('Gene-commentary_type')
  if v is not None and v.attrib.get('value')=='mRNA':
   ac=y.findtext('Gene-commentary_accession');vv=y.findtext('Gene-commentary_version')
   if ac and vv and ac+'.'+vv in counts.index:found.add(ac+'.'+vv)
 markers[gene]=sorted(found)
 print('MARKER_ACCESSIONS',gene,sorted(found))
(root/'gene_accession_mapping.json').write_text(json.dumps({'PRMT5':sorted(set(accs)),**markers},indent=2))
for gene,accnames in markers.items():
 pres=[a for a in accnames if a in counts.index]
 for cell in meta.cell.unique():
  a=meta[(meta.cell==cell)&(meta.condition=='siNG')].index;b=meta[(meta.cell==cell)&(meta.condition=='siPRMT5')].index
  if pres:
   z=counts.loc[pres].sum();x=cpm.loc[pres].mean();print('MARKER_SUM',cell,gene,'nrefseq',len(pres),'control_counts',z[a].tolist(),'PRMT5_counts',z[b].tolist(),'log2FC',round((x[b].mean()-x[a].mean()),3))
metrics=['NM_006109.5']
for cell in meta.cell.unique():
 x=meta[(meta.cell==cell)&(meta.condition=='siNG')].index;y=meta[(meta.cell==cell)&(meta.condition=='siPRMT5')].index
 matrix=counts[(counts.sum(axis=1)>60)&((counts>0).sum(axis=1)>=6)]
 l=log2=cpm.loc[matrix.index,y].mean(axis=1)-cpm.loc[matrix.index,x].mean(axis=1)
 diff=l.std();print('GENOME_WIDE_SUMMARY',cell,'NGENES',len(matrix),'logFC_median',l.median(),'mean',l.mean(),'q25',l.quantile(.25),'q75',l.quantile(.75),'SD',l.std())
 print('MOST_NEG',l.nsmallest(10).to_string());print('MOST_POS',l.nlargest(10).to_string())
lfc_p=cpm[meta[meta.condition=='siPRMT5'].index].mean(axis=1);lfc_c=cpm[meta[meta.condition=='siNG'].index].mean(axis=1)
full=pd.DataFrame({'control_log2CPM':cpm[meta[meta.condition=='siNG'].index].mean(axis=1),'pert_log2CPM':cpm[meta[meta.condition=='siPRMT5'].index].mean(axis=1)});full['lfc']=full.pert_log2CPM-full.control_log2CPM
for c in meta.cell.unique():
 a=meta[(meta.cell==c)&(meta.condition=='siNG')].index;b=meta[(meta.cell==c)&(meta.condition=='siPRMT5')].index
 full[cell_lfc:=c+'_lfc']=cpm[b].mean(axis=1)-cpm[a].mean(axis=1)
full.to_csv(root/'normalized_lfc_by_transcript.csv')
