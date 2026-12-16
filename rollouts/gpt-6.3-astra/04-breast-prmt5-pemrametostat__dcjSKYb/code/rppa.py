import requests,concurrent.futures as cf
def check(id):
 try:
  r=requests.get('https://api.figshare.com/v2/articles/'+str(id),timeout=12).json();print(id,r['title'][:45],[(x['name'],x['id']) for x in r['files'] if 'rppa' in x['name'].lower() or 'proteinarray' in x['name'].lower()]);
  for x in r['files']:
   if 'rppa' in x['name'].lower():open(str(id)+x['name'],'wb').write(requests.get(x['download_url'],timeout=35).content)
 except:pass
with cf.ThreadPoolExecutor(10) as ex:list(ex.map(check,[21637199,19700056,19139906,17002666,15160110,14541774,13681534,13237076,12624629,12280541,8053982,9170975,10918691]))
