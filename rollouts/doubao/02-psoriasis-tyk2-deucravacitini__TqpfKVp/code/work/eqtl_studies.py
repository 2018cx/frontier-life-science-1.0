import urllib.request, re, concurrent.futures as cf, time
def count(i):
    q=f'QTS{i:06d}'
    url=f'https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/{q}/'
    for t in range(3):
        try:
            req=urllib.request.Request(url, headers={'User-Agent':'Mozilla/5.0'})
            html=urllib.request.urlopen(req,timeout=40).read().decode()
            qtd=sorted(set(re.findall(r'(QTD\d+)/',html)))
            return q, len(qtd), qtd[:3]
        except Exception as e:
            time.sleep(2)
    return q, -1, []
with cf.ThreadPoolExecutor(max_workers=4) as ex:
    for q,n,first in sorted(ex.map(count, range(1,41))):
        print(q, n, first)
