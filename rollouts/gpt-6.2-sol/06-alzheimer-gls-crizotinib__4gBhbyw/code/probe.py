import concurrent.futures, requests
U=[
'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE118nnn/GSE118553/matrix/GSE118553_series_matrix.txt.gz',
'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE118553&targ=self&form=text&view=full',
'https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE118553&format=file',
'https://www.ebi.ac.uk/biostudies/api/v1/studies/E-GEOD-118553',
'https://gemma.msl.ubc.ca/rest/v2/datasets/GSE118553',
'https://api.cellxgene.cziscience.com/curation/v1/collections',
'https://sea-ad-single-cell-profiling.s3.amazonaws.com/?list-type=2',
'https://cellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com/cellxgene-census/v1/release.json',
'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE701nnn/GSE70138/suppl/GSE70138_Broad_LINCS_sig_info_2017-03-06.txt.gz',
'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE927nnn/GSE92742/suppl/GSE92742_Broad_LINCS_sig_info.txt.gz',
'https://maayanlab.cloud/sigcom-lincs/',
'https://lincs-dcic.s3.amazonaws.com/?list-type=2',
'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/crizotinib/property/InChIKey/JSON',
'https://data.rcsb.org/rest/v1/core/chemcomp/VGH',
'https://search.rcsb.org/rcsbsearch/v2/metadata/schema']
def f(url):
 try:
  r=requests.get(url,timeout=18,stream=True); b=next(r.iter_content(chunk_size=150),b'');print((r.status_code,r.headers.get('content-length'),r.headers.get('accept-ranges'),url,b))
 except Exception as e: print(url,repr(e))
with concurrent.futures.ThreadPoolExecutor() as pool:list(pool.map(f,U))
