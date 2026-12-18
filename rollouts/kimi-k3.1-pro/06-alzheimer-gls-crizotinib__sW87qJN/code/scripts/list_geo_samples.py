import gzip,sys,requests
for series,base in sys.argv[1:]:
 u=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={series}&targ=gsm&form=text&view=brief'
 r=requests.get(u,timeout=120);print(r.status_code,len(r.content));open('/app/data/'+series+'_gsm.soft','w').write(r.text)
 for b in r.text.split('^SAMPLE = ')[1:]:
  lines=b.splitlines(); meta={l.split(' = ',1)[0]:l.split(' = ',1)[1] for l in lines if ' = ' in l}
  print(meta.get('!Sample_geo_accession'),meta.get('!Sample_title'),meta.get('!Sample_source_name_ch1'));print('\n'.join(l for l in lines if l.startswith('!Sample_characteristics')))
