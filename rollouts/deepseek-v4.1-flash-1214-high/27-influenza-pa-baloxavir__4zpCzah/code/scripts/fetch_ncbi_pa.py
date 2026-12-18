import urllib.request,urllib.parse,time,json
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
queries={
'A':'"Influenza A virus"[Organism] AND "polymerase acidic protein"[Title]',
'B':'"Influenza B virus"[Organism] AND "polymerase acidic protein"[Title]'}
for typ,q in queries.items():
    u=base+'esearch.fcgi?'+urllib.parse.urlencode(dict(db='protein',retmode='json',retmax=0,usehistory='y',term=q))
    d=json.loads(urllib.request.urlopen(u,timeout=30).read())['esearchresult']; count=int(d['count'])
    print(typ,count,d['webenv'])
    out=[]
    for start in range(0,count,400):
      vals=dict(db='protein',retmode='fasta',rettype='fasta',retstart=start,retmax=min(400,count-start),query_key=d['querykey'],WebEnv=d['webenv'])
      z=base+'efetch.fcgi?'+urllib.parse.urlencode(vals)
      for attempt in range(4):
       try: b=urllib.request.urlopen(z,timeout=120).read(); break
       except Exception as e:
        print('retry',typ,start,e); time.sleep(2*(attempt+1))
      out.append(b.decode()); print(typ,start,len(b)); time.sleep(.5)
    open('/app/analysis/raw/ncbi_pa_'+typ+'.faa','w').write(''.join(out))
