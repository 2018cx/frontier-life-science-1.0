# Consolidate traceable numbers from outputs
from pathlib import Path
print(Path('/app/analysis/out/gse104782_results.txt').read_text()[:1200])
print('\n---')
print(Path('/app/analysis/out/gse114007_results.txt').read_text()[:2500])
print('\n---')
print(Path('/app/analysis/out/gse255460_results.txt').read_text()[:1800])
print('\n---')
print(Path('/app/analysis/out/riluzole_public_perturb.txt').read_text())
print('\n---')
print(Path('/app/analysis/out/gse162510_paired.txt').read_text()[:1500])
