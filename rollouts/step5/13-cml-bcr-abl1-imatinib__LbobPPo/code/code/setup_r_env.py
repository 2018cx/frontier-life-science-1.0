import concurrent.futures
import hashlib
import io
import json
import pathlib
import tarfile
import zipfile

import requests
import zstandard


PLAN = pathlib.Path('/app/tools/r_plan.json')
CACHE = pathlib.Path('/app/tools/mamba/pkgs')
ENV = pathlib.Path('/app/tools/r-env')


def md5sum(path):
    digest = hashlib.md5()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def fetch(package):
    target = CACHE / package['fn']
    if target.exists() and md5sum(target) == package['md5']:
        return target
    response = requests.get(package['url'], timeout=300)
    response.raise_for_status()
    target.write_bytes(response.content)
    if md5sum(target) != package['md5']:
        raise ValueError(f"MD5 mismatch for {package['fn']}")
    return target


def extract(path):
    if path.suffix == '.conda':
        with zipfile.ZipFile(path) as archive:
            for name in archive.namelist():
                if not name.endswith('.tar.zst'):
                    continue
                reader = zstandard.ZstdDecompressor().stream_reader(io.BytesIO(archive.read(name)))
                with tarfile.open(fileobj=reader, mode='r|*') as tar:
                    tar.extractall(ENV, filter='fully_trusted')
    else:
        with tarfile.open(path, mode='r:*') as tar:
            prefix = path.name[:-len('.tar.bz2')]
            members = []
            for member in tar.getmembers():
                if member.name.startswith(prefix + '/'):
                    member.name = member.name[len(prefix) + 1:]
                members.append(member)
            tar.extractall(ENV, members=members, filter='fully_trusted')


def main():
    ENV.mkdir(parents=True, exist_ok=True)
    packages = json.loads(PLAN.read_text())['actions']['FETCH']
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as executor:
        paths = list(executor.map(fetch, packages))
    cached = [path for path in CACHE.iterdir() if path.name.endswith(('.conda', '.tar.bz2'))]
    paths = list(dict.fromkeys(paths + cached))
    for index, path in enumerate(paths, start=1):
        extract(path)
        if index % 10 == 0:
            print('extracted', index, 'of', len(paths), flush=True)
    print('extracted', len(paths), 'packages', flush=True)


if __name__ == '__main__':
    main()
