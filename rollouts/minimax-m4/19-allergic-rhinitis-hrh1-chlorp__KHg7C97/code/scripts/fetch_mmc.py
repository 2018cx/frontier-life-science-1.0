import subprocess, os
base='/app/analysis/raw/trpv1_h1_supp'; os.makedirs(base,exist_ok=True)
ua='Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 Chrome/120 Safari/537.36'
for i in range(1,11):
 for ext in ['pdf','xlsx','zip','docx']:
  url=f'https://ars.els-cdn.com/content/image/1-s2.0-S2211124722007586-mmc{i}.{ext}'
  out=f'{base}/mmc{i}.{ext}'
  p=subprocess.run(['curl','-sSL','--max-time','90','--doh-url','https://1.1.1.1/dns-query','-A',ua,'-e','https://www.sciencedirect.com/','-o',out,'-w','%{http_code}',url],capture_output=True,text=True)
  code=p.stdout.strip()
  if code=='200': print(code,os.path.getsize(out),out)
  else: os.unlink(out)
