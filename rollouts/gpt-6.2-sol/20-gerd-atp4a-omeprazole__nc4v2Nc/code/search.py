import requests,concurrent.futures,re
from bs4 import BeautifulSoup
qs={'sp':'"Spicer" "ciliated" "ATPase" "achlorhydria" filetype:pdf','scar':'"Scarff" "ATPase" "knockout" "stomach" filetype:pdf','b':'"Sites of Reaction of the Gastric" "22438" filetype:pdf','g':'"937679" "Omeprazole" pdf','wall':'"Wallmark" "acid-induced transformation" omeprazole pdf','fel':'"Fellenius" "1981" "omeprazole" "histamine" "acid secretion" pdf','all':'gastric gland histamine gastrin carbachol omeprazole acid secretion original data graph'}
def f(v):
 k,q=v
 try:
  r=requests.get('https://www.google.com/search',params={'q':q,'num':10},headers={'User-Agent':'Mozilla/5.0'},timeout=10)
  s=BeautifulSoup(r.text,'html.parser'); print(k,r.status_code,[(a.get_text(' ',strip=True)[:130],a.get('href','')) for a in s.find_all('a') if re.match(r'/url\?q=|^https://',a.get('href','')) and not 'google.' in a.get('href','')][:30],flush=True)
 except Exception as e: print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor() as ex:list(ex.map(f,qs.items()))
