exec(open('analysis/acquire.py').read().split('get=')[0])
import json
get={'dryilfiles':'https://datadryad.org/api/v2/versions/351235/files','drybfiles':'https://datadryad.org/api/v2/versions/223126/files'}
for x in json.load((p/'mendadr').open()):
 n=x['filename']; get[n.replace('Mendeley Data ','bias_')]=x['content_details']['download_url']
for a in [32984445,7716779,24711681,136877,10198580,7649183,709918]:
 for x in json.load((p/f'figmeta{a}').open())['files']:
  get[f'fig_{a}_{x["id"]}.'+x['name'].split('.')[-1]]=x['download_url']
exec('def f(x):'+open('analysis/acquire.py').read().split('def f(x):')[1])
