import concurrent.futures as c, requests as r,pathlib,time
root=pathlib.Path('data/raw')
urls={
 'ccle_cbio_muts':'https://media.githubusercontent.com/media/cBioPortal/datahub/master/public/ccle_broad_2019/data_mutations.txt',
 'ccle_cbio_clin':'https://media.githubusercontent.com/media/cBioPortal/datahub/master/public/ccle_broad_2019/data_clinical_sample.txt',
 'cbioEGFR':'https://www.cbioportal.org/api/molecular-profiles/ccle_broad_2019_mutations/mutations?sampleListId=ccle_broad_2019_all&entrezGeneId=1956&projection=DETAILED&pageSize=10000',
 'bioc22':'https://raw.githubusercontent.com/UCLouvain-CBIO/depmap/master/inst/extdata/metadata_22Q2.csv',
 'eh2':'https://experimenthub.bioconductor.org/metadata/experimenthub.sqlite3',
 'cmp':'https://cellmodelpassports.sanger.ac.uk/downloads',
 'score':'https://score.depmap.sanger.ac.uk/downloads',
 'projectscore':'https://api.cellmodelpassports.sanger.ac.uk/swagger.json',
 'cancerdep':'https://api.github.com/search/repositories?q=depmap+crisprgeneeffect',
 'cptac':'https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD005336',
 'pbmc':'https://www.cbioportal.org/api/studies/ccle_broad_2019/molecular-profiles',
}
def f(q):
 n,u=q;t=root/n;now=time.monotonic()
 try:
  with r.get(u,timeout=(12,30),stream=True) as s:
   s.raise_for_status()
   with open(str(t)+'.part','wb') as a:
    for b in s.iter_content(262144):a.write(b)
   pathlib.Path(str(t)+'.part').replace(t)
  print(n,t.stat().st_size,round(time.monotonic()-now,2),flush=True)
 except Exception as e:print(n,repr(e),flush=True)
with c.ThreadPoolExecutor() as e:list(e.map(f,urls.items()))
