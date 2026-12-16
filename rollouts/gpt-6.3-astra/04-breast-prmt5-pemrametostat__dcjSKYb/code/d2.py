import requests,concurrent.futures as cf,os
base='https://api.figshare.com/v2/file/download/'
def get(i):
 a=i*8000000;b=min(a+7999999,169170789);r=requests.get(base+'16718888',headers={'Range':f'bytes={a}-{b}'},timeout=160);assert len(r.content)==b-a+1;open('d2_'+str(i),'wb').write(r.content)
with cf.ThreadPoolExecutor(8) as ex:list(ex.map(get,range(22)))
