from concurrent.futures import ThreadPoolExecutor
import requests,pathlib
D=pathlib.Path('data'); root='https://ftp.ncbi.nlm.nih.gov/geo/series/'
urls={
'GSE150910.counts.gz':root+'GSE150nnn/GSE150910/suppl/GSE150910_gene-level_count_file.csv.gz',
'GSE150910.kallisto.gz':root+'GSE150nnn/GSE150910/suppl/GSE150910_de-identified_chp_kallisto_count_summary.csv.gz',
'GSE199152.counts.gz':root+'GSE199nnn/GSE199152/suppl/GSE199152_GeneCount.tsv.gz',
'GSE199152.meta.gz':root+'GSE199nnn/GSE199152/matrix/GSE199152_series_matrix.txt.gz',
'GSE150910.meta.gz':root+'GSE150nnn/GSE150910/matrix/GSE150910_series_matrix.txt.gz',
'GSE71351.matrix.gz':root+'GSE71nnn/GSE71351/matrix/GSE71351_series_matrix.txt.gz',
'gpl10558.gz':'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL10nnn/GPL10558/annot/GPL10558.annot.gz',
'ucsc_dataset':'https://cells.ucsc.edu/dataset.json',
'ucsc_datasetmeta':'https://cells.ucsc.edu/datasetMeta.json',
}
def get(item):
 k,url=item
 for i in range(3):
  try:
   with requests.get(url if not i else url+f'?dl={i}',stream=True,timeout=(8,40)) as r:
    print(k,r.status_code,r.headers.get('content-length'),flush=True)
    if not r.ok:continue
    with (D/(k+'.part')).open('wb') as out:
     for b in r.iter_content(1048576):out.write(b)
    (D/(k+'.part')).rename(D/k);return
  except Exception as e:print(k,e,flush=True)
list(ThreadPoolExecutor().map(get,urls.items()))
