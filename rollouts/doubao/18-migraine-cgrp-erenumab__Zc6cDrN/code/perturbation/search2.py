import subprocess, json, urllib.parse
def curl(url):
    r=subprocess.run(['curl','-s','--http1.1','--retry','2','--max-time','45',url],capture_output=True,text=True)
    return r.stdout
# ENA: single encoding
for q in ['erenumab','Aimovig','AMG334']:
    qq=urllib.parse.quote(f'title LIKE "%{q}%" OR description LIKE "%{q}%"', safe='')
    raw=curl(f'https://www.ebi.ac.uk/ena/portal/api/search?result=study&query={qq}&fields=study_accession,study_title&format=tsv&limit=20')
    print(f'ENA {q}:', repr(raw[:300]))
# check the token-noise BioStudies hits
for acc in ['E-GEOD-67988','E-GEOD-11486','E-MTAB-8620']:
    raw=curl(f'https://www.ebi.ac.uk/biostudies/api/v1/studies/{acc}')
    try:
        d=json.loads(raw); print(acc, '->', d.get('title','?')[:110])
    except Exception: print(acc,'parse fail',raw[:100])
# NCBI retry verbose status
r=subprocess.run(['curl','-s','-o','/dev/null','-w','%{http_code}','--http1.1','--max-time','30',
  'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi?retmode=json'],capture_output=True,text=True)
print('NCBI einfo HTTP status:', r.stdout or r.stderr)
r=subprocess.run(['curl','-s','-o','/dev/null','-w','%{http_code}','--http1.1','--max-time','30',
  'https://www.ncbi.nlm.nih.gov/geo/'],capture_output=True,text=True)
print('NCBI GEO HTTP status:', r.stdout or r.stderr)
