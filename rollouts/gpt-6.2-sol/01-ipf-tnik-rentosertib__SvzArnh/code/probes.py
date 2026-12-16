import requests,concurrent.futures,pathlib
D=pathlib.Path('/app/data')
base='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE47nnn/GSE47460/matrix/GSE47460-GPL14550_series_matrix.txt.gz'
solr='https://www.ebi.ac.uk/biostudies/arrayexpress/studies'
urls={'ftp_debug':base,'geo_dl':'https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=matrix&acc=GSE47460','geo_quick':'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE47460&targ=self&form=text&view=quick','ftp_q':base+'?x=1','ftp_range':base,'geo_gpl':'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL14550&targ=self&view=full&form=text','ae_gse':solr+'/E-GEOD-47460','recount':'https://recount-opendata.s3.amazonaws.com/recount3/human/data_sources/geo/metadata/geo.recount_project.MD.gz','hca':'https://api.cellxgene.cziscience.com/curation/v1/collections','pdbe_lig':'https://www.ebi.ac.uk/pdbe/api/pdb/compound/in_pdb/A1D8H','rcsb_lig':'https://files.rcsb.org/ligands/download/A1D8H.cif','rcsb_schema':'https://search.rcsb.org/rcsbsearch/v2/openapi.json','patent_raw':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/1919108/CSV','patent_desc':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/1919108/description/JSON'}
for pdb in ['2x7f','5ax9','5cwz','5d7a','6ra5','6ra7','7xzq','7xzr','8wm0','8x88','9xw0','8zml']:
 urls[pdb+'.cif']='https://files.rcsb.org/download/'+pdb+'.cif'
def f(kv):
 k,v=kv
 try:
  with requests.get(v,headers={'Range':'bytes=0-99999'} if k=='ftp_range' else {},stream=True,timeout=22) as r:
   print(k,r.status_code,r.headers.get('Content-Length'),r.headers.get('Content-Type'),flush=True)
   if r.ok or k=='ftp_debug':
    with (D/k).open('wb') as o:
     for ch in r.iter_content(1048576):o.write(ch)
 except Exception as e: print(k,e,flush=True)
list(concurrent.futures.ThreadPoolExecutor().map(f,urls.items()))
