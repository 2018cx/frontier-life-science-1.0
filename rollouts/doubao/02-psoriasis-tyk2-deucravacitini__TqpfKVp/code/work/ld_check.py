import json, urllib.request, time
pairs=[('rs34536443','rs12720356'),('rs34536443','rs2304256'),('rs12720356','rs2304256'),
       ('rs34536443','rs280497'),('rs280497','rs280519'),('rs280497','rs2304256'),('rs2304256','rs280519')]
def get(url,tries=5):
    for i in range(tries):
        try:
            req=urllib.request.Request(url,headers={'Content-type':'application/json','User-Agent':'Mozilla/5.0'})
            return json.load(urllib.request.urlopen(req,timeout=30))
        except Exception as e:
            last=e; time.sleep(2*(i+1))
    raise last
for a,b in pairs:
    url=f'https://rest.ensembl.org/ld/human/{a}/1000GENOMES:phase_3:EUR?attribs=r2,d_prime;variant_name={b}'
    try:
        d=get(url)
        hit=[x for x in d if x.get('variation')==b]
        print(a,b, ('r2=%.3f Dp=%s'%(float(hit[0]['r2']),hit[0]['d_prime'])) if hit else 'absent (r2 below endpoint threshold / >window)')
    except Exception as e:
        print(a,b,'ERR',repr(e)[:80])
    time.sleep(1.5)
