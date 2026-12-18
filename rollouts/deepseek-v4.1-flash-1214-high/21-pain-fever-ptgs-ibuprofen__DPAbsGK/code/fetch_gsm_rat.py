import requests,re,os,time, concurrent.futures
base='/app/analysis/rat_gsm'; os.makedirs(base,exist_ok=True)
# GSM5967180..GSM5967282 correspond samples 1..103? determine list from series brief
text=requests.get('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199231&targ=self&form=text&view=brief',timeout=60).text
gsms=re.findall(r'!Series_sample_id = (GSM\d+)',text)
print('n gsms',len(gsms),gsms[:3],gsms[-3:])
def get(gsm):
 out=f'{base}/{gsm}.txt'
 if os.path.exists(out) and os.path.getsize(out)>100000: return gsm,'cached'
 for j in range(3):
  try:
   r=requests.get(f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gsm}&targ=self&form=text&view=full',timeout=90)
   if r.status_code==200 and b'!sample_table_begin' in r.content:
    open(out,'wb').write(r.content); return gsm,len(r.content)
  except Exception as e: pass
  time.sleep(1)
 return gsm,'FAIL'
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
 for res in ex.map(get,gsms): print(res,flush=True)
