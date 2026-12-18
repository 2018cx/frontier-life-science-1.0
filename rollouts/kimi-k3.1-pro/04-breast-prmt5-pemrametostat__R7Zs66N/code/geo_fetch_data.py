import requests,gzip,io,pathlib,xml.etree.ElementTree as ET,json
out=pathlib.Path('/app/analysis/geo');out.mkdir(exist_ok=True)
ids=['236496','236499','236500']
for n in ids:
 acc='GSE'+n; pre='GSE'+n[:3]+'nnn'
 for suffix in ['_series_matrix.txt.gz','_soft.txt.gz','_RAW.tar']:
  url=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{pre}/{acc}/'+('suppl' if suffix=='_RAW.tar' else 'matrix' if suffix.startswith('_series') else 'soft')+'/'+acc+suffix
  r=requests.get(url,timeout=120);print(url,r.status_code,len(r.content),r.headers.get('Content-Type'))
  if r.ok:(out/(acc+suffix)).write_bytes(r.content)
# minimal GEO metadata via SOFT in archive no literature text
for f in out.glob('*soft.txt.gz'):
 text=gzip.open(f,'rt').read()
 for line in text.splitlines():
  if any(line.startswith(x) for x in ['!Series_title','!Series_summary','!Series_supplementary','!Series_sample_id','!Sample_title','!Sample_source_name_ch1','!Sample_characteristics_ch1','!Sample_supplementary_file','!Sample_description','!Sample_library_strategy','!Sample_data_processing','!Sample_table_begin','ID_REF','VALUE','!Sample_table_end','!Series_platform_id']): print(line)
  elif line.startswith('!Sample_') or line.startswith('!Series_'): pass
(out/'metadata_extract.txt').write_text('\n'.join([]))
