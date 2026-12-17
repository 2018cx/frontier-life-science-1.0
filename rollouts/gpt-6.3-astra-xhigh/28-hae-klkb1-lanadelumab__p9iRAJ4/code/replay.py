"""Reproduce the tables and figure from the archived inputs without refreshing any records."""
import sys,hashlib,subprocess
from pathlib import Path
base=Path(__file__).resolve().parent
for line in (base/'inputs.sha256').read_text().splitlines():
    digest,name=line.split('  ',1)
    assert hashlib.sha256((base/name).read_bytes()).hexdigest()==digest,name
for script,log in [('genetics','genetics'),('clinical','clinical'),('analyze_structure','structure'),('checkpoints','checkpoints'),('selectivity','selectivity'),('crosscheck','crosscheck'),('figure','figure')]:
    print('Executing',script,flush=True)
    text=subprocess.check_output([sys.executable, str(base/(script+'.py'))],cwd=base)
    output=base/'results'/(log+'.txt')
    if output.exists() and output.read_bytes()!=text: print('Log differs',log)
    output.write_bytes(text)
print('Finished all analyses')
