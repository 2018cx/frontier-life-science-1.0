exec(open('/app/analysis/start.py').read().split('urls=')[0].replace('timeout=25','timeout=130'))
import json
files=json.load(open('fig'))['files'];print([x['name'] for x in files if 'Mut' in x['name'] or 'Protein' in x['name'] or 'Log' in x['name']]);urls={x['name']:x['download_url'] for x in files if x['id'] in [46489063,46489732,46489771,46490878,46486180] or 'Mutations' in x['name']}
with cf.ThreadPoolExecutor(10) as ex:list(ex.map(get,urls.items()))
