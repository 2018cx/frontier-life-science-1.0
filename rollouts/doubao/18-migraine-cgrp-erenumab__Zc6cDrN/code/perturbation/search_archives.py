import subprocess, json, urllib.parse, sys
def curl(url):
    r=subprocess.run(['curl','-s','--http1.1','--retry','2','--max-time','45',url],capture_output=True,text=True)
    return r.stdout
# 1) BioStudies: erenumab / Aimovig / AMG334 - count non-literature accessions
for q in ['erenumab','Aimovig','AMG334','AMG%20334']:
    raw=curl(f'https://www.ebi.ac.uk/biostudies/api/v1/search?query={q}&pageSize=100')
    try:
        d=json.loads(raw); hits=d.get('hits',[])
        nonlit=[h['accession'] for h in hits if not h['accession'].startswith('S-EPMC')]
        print(f'BioStudies query={q}: totalHits={d.get("totalHits")} non_literature={nonlit[:10]}')
    except Exception as e:
        print(f'BioStudies query={q}: FAIL {raw[:120]}')
# 2) ENA portal (proper encoding)
for q in ['erenumab','Aimovig','AMG334']:
    qq=urllib.parse.quote(f'title LIKE "%{q}%" OR description LIKE "%{q}%"')
    raw=curl(f'https://www.ebi.ac.uk/ena/portal/api/search?result=study&query={qq}&fields=study_accession,study_title&format=tsv&limit=20')
    print(f'\nENA query={q}:\n{raw[:500] if raw.strip() else "(empty)"}')
# 3) NCBI eutils: GEO data sets
for q in ['erenumab','Aimovig','AMG334']:
    qq=urllib.parse.quote(q)
    raw=curl(f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&term={qq}&retmax=20&retmode=json')
    print(f'\nNCBI gds esearch {q}: {raw[:300] if raw else "(no response)"}')
