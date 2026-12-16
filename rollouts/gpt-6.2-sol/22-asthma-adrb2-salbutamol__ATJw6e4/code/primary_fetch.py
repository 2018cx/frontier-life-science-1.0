exec(open('analysis/acquire.py').read().split('get=')[0])
get={f'figmeta{a}':f'https://api.figshare.com/v2/articles/{a}' for a in [32984445,7716779,24711681,136877,10198580,7649183,709918,365507,24337888]}
get.update({'dryIL':'https://datadryad.org/api/v2/datasets/doi%3A10.5061%2Fdryad.jh9w0vtnj','dryb':'https://datadryad.org/api/v2/datasets/doi%3A10.25338%2Fb89h1t','mendadr':'https://data.mendeley.com/public-api/datasets/35y96pm6pf/files?version=3&folder_id=root','aidb1':'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pcassay&term=ADRB1%20OR%20%22adrenergic%20%CE%B21%20receptor%22&retmode=json&retmax=400'})
exec('def f(x):'+open('analysis/acquire.py').read().split('def f(x):')[1])
for path in p.glob('figmeta*'):
 j=__import__('json').load(path.open());print(path.name,j.get('doi'),j.get('description','')[:350],[(x['name'],x['download_url'],x['size']) for x in j.get('files',[])],flush=True)
