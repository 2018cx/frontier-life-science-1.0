import concurrent.futures,requests,pathlib
U={
'blood-primary.html':'https://pmc.ncbi.nlm.nih.gov/articles/PMC3236123/',
'blood-primary.pdf':'https://pmc.ncbi.nlm.nih.gov/articles/PMC3236123/pdf/zh6418.pdf',
'rct-primary.html':'https://pmc.ncbi.nlm.nih.gov/articles/PMC3853527/',
'neo-primary.html':'https://pmc.ncbi.nlm.nih.gov/articles/PMC5176365/',
'cats-primary.html':'https://pmc.ncbi.nlm.nih.gov/articles/PMC5435072/',
'rct-wiley.html':'https://bpspubs.onlinelibrary.wiley.com/doi/full/10.1111/bcp.12095',
'labs.pdf':'https://ndownloader.figshare.com/files/69958098',
'ko-high.pdf':'https://syndication.highwire.org/content/doi/10.1074/jbc.M001558200',
'bes-high.pdf':'https://syndication.highwire.org/content/doi/10.1074/jbc.272.36.22438',
'aps.pdf':'https://journals.physiology.org/doi/pdf/10.1152/ajpgi.1983.245.1.G64',
'ct-ph.json':'https://clinicaltrials.gov/api/v2/studies/NCT01077076',
'nature.html':'https://www.nature.com/articles/s41586-018-0003-5',
'nature2.html':'https://www.nature.com/articles/s41467-019-08475-x',
}
def f(x):
 k,u=x
 try:
  r=requests.get(u,timeout=14);t=r.headers.get('content-type',''); print(k,r.status_code,len(r.content),t,flush=True)
  if r.ok and len(r.content)>1000:pathlib.Path('analysis/raw',k).write_bytes(r.content)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor() as e:list(e.map(f,U.items()))
