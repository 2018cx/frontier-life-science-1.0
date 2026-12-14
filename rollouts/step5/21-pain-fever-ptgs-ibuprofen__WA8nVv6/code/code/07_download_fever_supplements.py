import ftplib
import pathlib
import requests
from urllib.parse import urlparse

OUT = pathlib.Path('/app/analysis/data')
items = {
    'S-EPMC9618080': ['pnas.2122562119.sapp.pdf'],
    'S-EPMC9788766': ['sciadv.add5463_sm.pdf'],
    'S-EPMC5325121': ['mmc1.pdf'],
    'S-EPMC7612276': ['EMS139278-supplement-Supplementary_Materials.pdf'],
    'S-EPMC5261610': ['pone.0170468.s001.pdf', 'pone.0170468.s002.zip'],
}
for accession, filenames in items.items():
    for filename in filenames:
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
        (OUT / filename).write_bytes(content)
        print(accession, filename, len(content))
