import requests,concurrent.futures as cf,os
def fetch(pair):
 k,u=pair
 try:
  if os.path.exists(k):return
  r=requests.get(u,timeout=35);print(k,r.status_code,len(r.content),flush=True)
  if r.ok:open(k,'wb').write(r.content)
 except Exception as e:print(k,str(e)[:100])
def batch(d):list(cf.ThreadPoolExecutor(12).map(fetch,d.items()))
genes=dict(zip('KLKB1 F11 F12 KNG1 SERPING1 PLG F2 F10 F9 F7 KLK1 PRSS1 PROC C1S'.split(),'P03952 P03951 P00748 P01042 P05155 P00747 P00734 P00742 P00740 P08709 P06870 P07477 P04070 P09871'.split()))
if __name__=='__main__':
 batch({**{k:'https://rest.uniprot.org/uniprotkb/'+v+'.json' for k,v in genes.items()},**{n:'https://clinicaltrials.gov/api/v2/studies/NCT'+n for n in ['02586805','05139810','04030598','04656418','03873116','02870972']},'4OGY':'https://files.rcsb.org/download/4OGY.pdb','thera':'https://opig.stats.ox.ac.uk/webapps/sabdab-sabpred/static/downloads/TheraSAbDab_SeqStruc_OnlineDownload.csv','cv.gz':'https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz'})
