import requests,concurrent.futures,pathlib
out=pathlib.Path('/app/data')
ftp='https://ftp.ncbi.nlm.nih.gov/geo/'
urls={
'GSE47460-GPL14550.gz':ftp+'series/GSE47nnn/GSE47460/matrix/GSE47460-GPL14550_series_matrix.txt.gz',
'GSE47460-GPL6480.gz':ftp+'series/GSE47nnn/GSE47460/matrix/GSE47460-GPL6480_series_matrix.txt.gz',
'GSE32537.gz':ftp+'series/GSE32nnn/GSE32537/matrix/GSE32537_series_matrix.txt.gz',
'GPL14550.annot.gz':ftp+'platforms/GPL14nnn/GPL14550/annot/GPL14550.annot.gz',
'GPL6480.annot.gz':ftp+'platforms/GPL6nnn/GPL6480/annot/GPL6480.annot.gz',
'GPL6244.annot.gz':ftp+'platforms/GPL6nnn/GPL6244/annot/GPL6244.annot.gz',
'GSE136831.genes.gz':ftp+'series/GSE136nnn/GSE136831/suppl/GSE136831_AllCells.GeneIDs.txt.gz',
'GSE136831.meta.gz':ftp+'series/GSE136nnn/GSE136831/suppl/GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz',
'GSE136831.barcodes.gz':ftp+'series/GSE136nnn/GSE136831/suppl/GSE136831_AllCells.cellBarcodes.txt.gz',
'GSE136831.counts.gz':ftp+'series/GSE136nnn/GSE136831/suppl/GSE136831_RawCounts_Sparse.mtx.gz',
'rentosertib.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/164938183/record/SDF',
'TNIK.fasta':'https://rest.uniprot.org/uniprotkb/Q9UKE5.fasta',
}
def f(kv):
 k,v=kv
 try:
  with requests.get(v,stream=True,timeout=90) as r:
   r.raise_for_status(); print(k,r.headers.get('Content-Length'),flush=True)
   with open(out/(k+'.part'),'wb') as w:
    for ch in r.iter_content(1048576): w.write(ch)
   (out/(k+'.part')).rename(out/k)
 except Exception as e: print(k,e,flush=True)
list(concurrent.futures.ThreadPoolExecutor().map(f,urls.items()))
