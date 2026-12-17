import requests,pathlib,gzip,concurrent.futures as cf,time
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
D=pathlib.Path(__file__).resolve().parent/'data'
soft=D/'GSE152805_family.soft.gz';base='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152805/soft/'
if not soft.exists():soft.write_bytes(requests.get(base+soft.name).content)
urls=[l.split(' = ')[1].replace('ftp://','https://') for l in gzip.open(soft,'rt').read().splitlines() if l.startswith('!Sample_supplementary_file')];print(len(urls),flush=True)
def fetch(u):
 path=D/u.split('/')[-1]
 if path.exists():return
 s=requests.Session();s.mount('https://',HTTPAdapter(max_retries=Retry(total=4,backoff_factor=1,status_forcelist=[429,500,502,503,504])));r=s.get(u,timeout=130);r.raise_for_status();assert r.content[:2]==b'\x1f\x8b';path.write_bytes(r.content);print(path.name,len(r.content),flush=True)
with cf.ThreadPoolExecutor(5) as pool: list(pool.map(fetch,sorted(urls,key=lambda u:('_SY_' in u,'mtx' not in u))))
