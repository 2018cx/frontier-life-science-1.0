import gemmi,urllib.request,xml.etree.ElementTree as ET
for comp in ['C5U','6UB','A1AC8']:
 url=f'https://data.rcsb.org/rest/v1/core/chemcomp/{comp}'
 j=__import__('json').loads(urllib.request.urlopen(url,timeout=45).read())
 print(comp,j['chem_comp']['formula'],j['chem_comp']['name'])
