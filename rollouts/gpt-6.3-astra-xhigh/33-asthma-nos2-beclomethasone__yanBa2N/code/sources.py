"""Record the data files with origins, including selectors used for large remote archives."""
from geo import *
import hashlib, pandas as pd
rows=[]
for file in sorted(raw.iterdir()):
 n=file.name;g=n.split('_')[0].split('-')[0].split('.')[0];u=None
 if n.startswith('GSE'):
  sub='matrix' if 'series_matrix' in n else 'suppl';u=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/{sub}/{n}'
 elif n.startswith('GPL'):
  u=f'https://ftp.ncbi.nlm.nih.gov/geo/platforms/{g[:-3]}nnn/{g}/annot/{n}' if 'annot' in n else f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={g}&targ=self&form=text&view=full'
 elif n.endswith('.cif.gz'):u=f'https://files.rcsb.org/download/{g.upper()}.cif.gz'
 elif n.endswith('.sdf'):u='https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/'+n[:-4].replace('_','%20')+'/SDF'
 elif n.startswith('NCT'):u='https://clinicaltrials.gov/api/v2/studies/'+g+'?fields=NCTId,HasResults,Condition,DesignModule,ArmsInterventionsModule,OutcomeMeasuresModule'
 elif n.startswith('P') and n.endswith('.json'):u='https://www.ebi.ac.uk/pdbe/api/mappings/all_isoforms/'+g
 elif n.endswith('pdb.txt'):u='https://rest.uniprot.org/uniprotkb/'+n[:6]+'.txt'
 elif n.startswith('AID') or 'protocol.txt' in n:
  aid=re.search(r'\d+',n)[0];u='https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/'+aid+'/';u+='description/JSON' if 'protocol' in n else 'CSV?cid='+('20469,21700,62965,9934186,5743,5754,2244,2519,1983,444036' if aid=='720691' else '20469,21700,5743,6013,2519' if aid in ['743040','720693'] else '20469,21700,5743,5757,6013,5991,5819,2519')
 elif n.startswith('finngen'):u='https://storage.googleapis.com/finngen-public-data-r12/'+('' if 'pheno' in n else 'summary_stats/release/')+n.split('.17_')[0]
 elif n.startswith('QTD'):u='https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000271/'+n.split('.17_')[0]
 elif n.startswith('Homo'):u='https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/'+n
 elif n.startswith('meta7'):u='https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/data_tables/dataset_metadata_r7.tsv'
 elif n.startswith('assay_annotations'):u='https://clowder.edap-cluster.com/api/files/68af6bd3e4b02565fc7c3aa8/blob'
 elif n.startswith('gtex_lung'):u='https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId=ENSG00000007171.16&tissueSiteDetailId=Lung&datasetId=gtex_v8&itemsPerPage=250'
 if not u:print('unmapped',n)
 with file.open('rb') as h:rows.append([n,file.stat().st_size,hashlib.file_digest(h,'sha256').hexdigest(),u])
t=pd.DataFrame(rows,columns=['file','bytes','local_sha256','upstream']);t.to_csv(base/'sources.tsv',sep='\t',index=False);print('inventory',len(t),'files',t.bytes.sum(),'bytes')
