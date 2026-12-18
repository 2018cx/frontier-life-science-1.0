import pathlib,requests,json,time
out=pathlib.Path('/app/data');s=requests.Session()
for gene in ['F12','PLG','F11']:
 ids=json.load(open(out/f'clinvar_{gene}_search.json'))['esearchresult']['idlist']
 print(gene,'expected',len(ids))
 for i in range(0,len(ids),100):
  r=s.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'clinvar','id':','.join(ids[i:i+100]),'retmode':'json'},timeout=90)
  print(gene,i,r.status_code,len(r.content),r.text[:70]);
  if r.ok and r.text.startswith('{'):
   out.joinpath(f'clinvar_{gene}_summary_{i}.json').write_text(r.text)
   d=r.json().get('result',{});print('n',len(d.get('uids',[])))
  time.sleep(.4)
