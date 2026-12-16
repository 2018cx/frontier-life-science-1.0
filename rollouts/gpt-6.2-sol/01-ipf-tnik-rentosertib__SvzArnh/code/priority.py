import requests,concurrent.futures,pathlib
D=pathlib.Path('data'); ext='https://ftp.ncbi.nlm.nih.gov/geo/series/'
urls={
'hist.gz':ext+'GSE124nnn/GSE124685/suppl/GSE124685_FPKM_Matrix_84_samples.txt.gz',
'hist_meta.gz':ext+'GSE124nnn/GSE124685/matrix/GSE124685_series_matrix.txt.gz',
'GSE130983.counts.gz':ext+'GSE130nnn/GSE130983/suppl/GSE130983_Counts_Human_Stim.txt.gz',
'GSE130983.meta.gz':ext+'GSE130nnn/GSE130983/matrix/GSE130983-GPL18573_series_matrix.txt.gz',
'GSE130348.counts.gz':ext+'GSE130nnn/GSE130348/suppl/GSE130348_HTSeq_datamatrix_named.txt.gz',
'GSE272972.tar':ext+'GSE272nnn/GSE272972/suppl/GSE272972_RAW.tar',
'GSE272972.meta.gz':ext+'GSE272nnn/GSE272972/matrix/GSE272972_series_matrix.txt.gz',
'hist_soft.gz':ext+'GSE124nnn/GSE124685/soft/GSE124685_family.soft.gz',
'patent_pdf':'https://patentimages.storage.googleapis.com/0d/8b/29/ce8b754b410874/US11530197.pdf',
}
def f(x):
 k,u=x
 for i in range(3):
  try:
   q=u if i==0 else u+'?rangecheck='+str(i)
   with requests.get(q,headers={'Range':'bytes=0-19999999'} if i else {},stream=True,timeout=(5,25)) as r:
    print(k,i,r.status_code,r.headers.get('Content-Range'),flush=True)
    if not r.ok:continue
    with (D/(k+'.part')).open('wb') as w:
     for ch in r.iter_content(1048576):w.write(ch)
    (D/(k+'.part')).rename(D/k);return
  except Exception as e:print(k,e,flush=True)
list(concurrent.futures.ThreadPoolExecutor().map(f,urls.items()))
