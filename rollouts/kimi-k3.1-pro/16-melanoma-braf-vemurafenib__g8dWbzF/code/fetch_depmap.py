from pathlib import Path
import hashlib
import requests

FILES = {
    'depmap_Model.csv': (46489732, 559182),
    'depmap_README.txt': (46500415, 37898),
    'depmap_AchillesCommonEssentialControls.csv': (46486180, 17000),
    'depmap_AchillesNonessentialControls.csv': (46486201, 11000),
    'depmap_AchillesScreenQCReport.csv': (46486213, 319000),
    'depmap_AvanaGuideMap.csv': (46486231, 15973000),
    'depmap_ScreenMap.csv': (46489624, 36000),
    'depmap_OmicsSomaticMutationsMAFProfile.maf': (46500373, 86836000),
    'depmap_CRISPRGeneEffect.csv': (46489063, 419330000),
    'depmap_AvanaRawReadcounts.csv': (46488025, 1019613000),
}

def download(path, file_id, approximate_size):
    path.with_suffix(path.suffix + ".part").unlink(missing_ok=True)
    if path.exists() and path.stat().st_size != 0:
        if abs(path.stat().st_size - approximate_size) > approximate_size * 0.06:
            raise RuntimeError(f'Unexpected size for {path}: {path.stat().st_size}')
        print(f'retained {path.name}: {path.stat().st_size} bytes', flush=True)
        return
    url = f'https://ndownloader.figshare.com/files/{file_id}'
    with requests.get(url, stream=True, timeout=(30, 600)) as response:
        response.raise_for_status()
        temporary = path.with_suffix(path.suffix + '.part')
        digest = hashlib.sha256()
        size = 0
        with temporary.open('wb') as output:
            for block in response.iter_content(4 * 1024 * 1024):
                output.write(block)
                digest.update(block)
                size += len(block)
        temporary.replace(path)
    if abs(size - approximate_size) > approximate_size * 0.06:
        raise RuntimeError(f'Incomplete or wrong {path}: {size} bytes')
    print(f'downloaded {path.name}: {size} bytes sha256={digest.hexdigest()}', flush=True)

root = Path('/app/data')
ONLY = {
    'depmap_AvanaRawReadcounts.csv',
}
for filename, (file_id, size) in FILES.items():
    if filename in ONLY or not (root / filename).exists():
        download(root / filename, file_id, size)
# Explicit profile-to-model join required by the 24Q2 MAF.

