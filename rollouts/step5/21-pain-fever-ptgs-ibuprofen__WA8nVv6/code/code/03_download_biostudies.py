import ftplib
import pathlib
import requests
import xml.etree.ElementTree as ET
from urllib.parse import urlparse

OUT = pathlib.Path('/app/analysis/data')
NS = {'g': 'http://graphpad.com/prism/Prism.htm'}

def download(accession, filename):
    url = f'https://www.ebi.ac.uk/biostudies/files/{accession}/{filename}'
    response = requests.get(url, allow_redirects=False, timeout=60)
    if response.status_code == 200:
        content = response.content
    else:
        location = response.headers['Location']
        parsed = urlparse(location)
        ftp = ftplib.FTP(parsed.hostname, timeout=90)
        ftp.login()
        chunks = []
        ftp.retrbinary('RETR ' + parsed.path, chunks.append)
        ftp.quit()
        content = b''.join(chunks)
    (OUT / filename).write_bytes(content)
    print(accession, filename, len(content), url)

for accession in ['S-EPMC5115700', 'S-EPMC6753944', 'S-EPMC8019688']:
    metadata = requests.get(f'https://www.ebi.ac.uk/biostudies/api/v1/studies/{accession}', timeout=90).json()
    def walk(value):
        if isinstance(value, dict):
            if value.get('type') == 'file' and 'path' in value:
                download(accession, value['path'])
            for child in value.values():
                walk(child)
        elif isinstance(value, list):
            for child in value:
                walk(child)
    walk(metadata)
