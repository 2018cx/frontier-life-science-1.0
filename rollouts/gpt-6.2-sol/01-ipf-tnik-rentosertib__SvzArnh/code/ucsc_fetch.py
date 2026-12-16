import requests,concurrent.futures,pathlib
D=pathlib.Path('data'); b='https://cells.ucsc.edu/lung-pf-control/'
base='https://ftp.ncbi.nlm.nih.gov/geo/series/'
urls={'ucsc_'+s:b+s for s in ['dataset.json','datasetDesc.json','exprMatrix.tsv.gz','exprMatrix.bin','exprMatrix.json','meta.tsv','meta.tsv.gz','exprMatrix.idx','exprMatrix.tsv.gz.tbi','matrix.mtx.gz','genes.tsv.gz','barcodes.tsv.gz']};urls.update({'GSE150910.counts.gz':base+'GSE150nnn/GSE150910/suppl/GSE150910_gene-level_count_file.csv.gz','GSE199152.counts.gz':base+'GSE199nnn/GSE199152/suppl/GSE199152_GeneCount.tsv.gz','GSE71351.matrix.gz':base+'GSE71nnn/GSE71351/matrix/GSE71351_series_matrix.txt.gz','gpl10558.gz':'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL10nnn/GPL10558/annot/GPL10558.annot.gz'})
def f(x):
 k,u=x
 try:
  r=requests.get(u,headers={'Range':'bytes=0-3999999'} if k.endswith(('bin','.gz')) else {},stream=True,timeout=(7,15));print(k,r.status_code,r.headers.get('Content-Length'),r.headers.get('Content-Range'),flush=True);
  if r.ok:
   with (D/k).open('wb') as w:
    for c in r.iter_content(1048576):w.write(c)
 except Exception as e:print(k,e,flush=True)
list(concurrent.futures.ThreadPoolExecutor().map(f,urls.items()))
