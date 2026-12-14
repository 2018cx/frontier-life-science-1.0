import ftplib
import pathlib
import requests
from urllib.parse import urlparse

out = pathlib.Path('/app/analysis/data/hypothalamus')
out.mkdir(parents=True, exist_ok=True)
accession = 'E-GEOD-34673'
metadata = requests.get(f'https://www.ebi.ac.uk/biostudies/api/v1/studies/{accession}', timeout=90).json()
paths = []
def walk(value):
    if isinstance(value, dict):
        if value.get('type') == 'file':
            paths.append(value['path'])
        for child in value.values():
            walk(child)
    elif isinstance(value, list):
        for child in value:
            walk(child)
walk(metadata)
for filename in paths:
    if filename.endswith('.CEL'):
        continue
    response = requests.get(f'https://www.ebi.ac.uk/biostudies/files/{accession}/{filename}', allow_redirects=False, timeout=60)
    if response.status_code == 200:
        content = response.content
    else:
        parsed = urlparse(response.headers['Location'])
        ftp = ftplib.FTP(parsed.hostname, timeout=120)
        ftp.login()
        chunks = []
        ftp.retrbinary('RETR ' + parsed.path, chunks.append)
        ftp.quit()
        content = b''.join(chunks)
    (out / filename).write_bytes(content)
    print(filename, len(content))
