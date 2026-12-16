exec(open('start.py').read().split('urls=')[0])
import json
urls={str(x['id'])+'_'+host.split('.')[0]:'https://'+host+'/files/'+str(x['id']) for x in json.load(open('fig'))['files'] if x['id'] in [46489732,46489063,46490878,46500376] for host in ['figshare.com/ndownloader','api.figshare.com/v2/file/download'.replace('/v2/file/download','/v2/file/download')]}
urls={k:v.replace('download/files','download') for k,v in urls.items()};urls['domain']='https://depmap.org/portal/download/api/downloads';urls['model2']='https://depmap-public.s3.amazonaws.com/Portal%20Downloads/Model.csv'
with cf.ThreadPoolExecutor(12) as ex:list(ex.map(get,urls.items()))
