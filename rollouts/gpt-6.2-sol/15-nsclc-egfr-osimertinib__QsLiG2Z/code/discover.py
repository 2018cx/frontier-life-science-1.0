import requests as r, concurrent.futures as c
jobs={
 'figsearch':('POST','https://api.figshare.com/v2/articles/search',{'search_for':'DepMap Public'}),
 'depget':('GET','https://api.figshare.com/v2/articles/27993248',None),
 'depget2':('GET','https://api.figshare.com/v2/articles/25412497',None),
 'deplist':('GET','https://api.figshare.com/v2/articles?resource_doi=10.25452/figshare.plus.27993248',None),
 'portal':('GET','https://depmap.org/portal/api/download/files',None),
 'github':('GET','https://raw.githubusercontent.com/depmap-consortium/depmap-support/master/README.md',None),
 'pubchemassays':('GET','https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/osimertinib/assaysummary/CSV',None),
 'acgt':('GET','https://raw.githubusercontent.com/cancerdatasci/depmapomics/master/README.md',None),
 'rdsanger':('GET','https://cog.sanger.ac.uk/cmp/download/score/ProjectScore_CRISPR_Corrected_Fold_Change.csv',None),
 'azdrugs':('GET','https://api.figshare.com/v2/articles/9393293',None),
}
def f(x):
 k,(m,u,p)=x
 try:
  z=r.request(m,u,json=p,timeout=12);print(k,z.status_code,len(z.content),z.text[:250],flush=True)
  if z.ok:open('data/raw/discover_'+k,'wb').write(z.content)
 except Exception as e: print(k,str(e),flush=True)
with c.ThreadPoolExecutor() as e:list(e.map(f,jobs.items()))
