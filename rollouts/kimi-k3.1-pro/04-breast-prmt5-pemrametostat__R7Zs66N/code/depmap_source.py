import requests
urls=['https://ndownloader.figshare.com/files/34008504',
'https://depmap.org/portal/download/api/download?file_name=DepMap+Public+24Q2%2FCRISPRGeneEffect.csv',
'https://api.figshare.com/v2/file/download/34008504',
'https://figshare.com/ndownloader/articles/24667905/versions/1',
'https://data.broadinstitute.org/DepMap/']
for url in urls:
 try:
  r=requests.get(url,timeout=45,stream=True)
  print(r.status_code,r.url,r.headers.get('content-length'),r.headers.get('content-type'))
  print(r.raw.read(300))
 except Exception as e: print(url,e)
