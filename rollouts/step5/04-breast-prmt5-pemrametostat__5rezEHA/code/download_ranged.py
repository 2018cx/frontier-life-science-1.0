import concurrent.futures
import os
import time
from pathlib import Path

import requests


FILE_ID = '46489063'
TOTAL_SIZE = 419330454
PARTS = 8
DESTINATION = Path('/app/data/depmap24q2/CRISPRGeneEffect.csv')
PART_DIR = Path('/app/data/depmap24q2/.parts')
PART_DIR.mkdir(exist_ok=True)


def fetch_part(part):
    start = TOTAL_SIZE * part // PARTS
    end = TOTAL_SIZE * (part + 1) // PARTS - 1
    path = PART_DIR / f'{part:02d}.part'
    for attempt in range(4):
        try:
            redirect = requests.get(f'https://ndownloader.figshare.com/files/{FILE_ID}', allow_redirects=False, timeout=60)
            redirect.raise_for_status()
            signed_url = redirect.headers['Location']
            response = requests.get(signed_url, headers={'Range': f'bytes={start}-{end}'}, stream=True, timeout=120)
            response.raise_for_status()
            if response.status_code != 206:
                raise RuntimeError(f'Expected 206, got {response.status_code}')
            received = 0
            with open(path, 'wb') as handle:
                for block in response.iter_content(1024 * 1024):
                    if block:
                        handle.write(block)
                        received += len(block)
            if received != end - start + 1:
                raise RuntimeError(f'Part {part}: received {received}, expected {end - start + 1}')
            print(f'part {part} complete: {received} bytes', flush=True)
            return part
        except Exception as error:
            print(f'part {part} attempt {attempt + 1}: {error}', flush=True)
            time.sleep(2)
    raise RuntimeError(f'Part {part} failed')


if __name__ == '__main__':
    with concurrent.futures.ThreadPoolExecutor(max_workers=PARTS) as executor:
        list(executor.map(fetch_part, range(PARTS)))
    with open(DESTINATION, 'wb') as output:
        for part in range(PARTS):
            with open(PART_DIR / f'{part:02d}.part', 'rb') as source:
                while block := source.read(1024 * 1024):
                    output.write(block)
    actual = DESTINATION.stat().st_size
    if actual != TOTAL_SIZE:
        raise RuntimeError(f'Final size {actual} != {TOTAL_SIZE}')
    print(f'complete: {DESTINATION} ({actual} bytes)', flush=True)
