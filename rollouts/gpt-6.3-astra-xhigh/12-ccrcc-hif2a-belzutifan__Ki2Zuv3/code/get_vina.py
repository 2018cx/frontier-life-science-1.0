"""Optional local installation: only needed on arm64 Debian if vina is not on PATH."""
from pathlib import Path
import hashlib, json, requests, subprocess, tempfile
here=Path(__file__).resolve().parent
for pkg, rec in json.loads((here/'vina_pkgs.json').read_text()).items():
    url='https://deb.debian.org/debian/'+rec['Filename']
    r=requests.get(url,timeout=60); r.raise_for_status()
    assert hashlib.sha256(r.content).hexdigest()==rec['SHA256']
    print(pkg,rec['SHA256'])
    with tempfile.NamedTemporaryFile(suffix='.deb') as out:
        out.write(r.content); out.flush()
        subprocess.run(['dpkg-deb','-x',out.name,here/'vina_local'],check=True)
