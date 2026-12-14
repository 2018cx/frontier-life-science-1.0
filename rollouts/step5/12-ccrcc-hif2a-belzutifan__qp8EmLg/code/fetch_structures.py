import requests, json
from pathlib import Path
outdir=Path('/app/analysis/structures'); outdir.mkdir(exist_ok=True)
records=['7W80','5TBM','6E3S']
for pdb in records:
    entry_url=f'https://data.rcsb.org/rest/v1/core/entry/{pdb}'
    r=requests.get(entry_url,timeout=60); r.raise_for_status()
    (outdir/f'{pdb}.entry.json').write_text(r.text)
    entry=r.json(); ids=entry['rcsb_entry_container_identifiers']
    r=requests.get(f'https://files.rcsb.org/download/{pdb}.cif',timeout=60); r.raise_for_status()
    (outdir/f'{pdb}.cif.cif').write_text(r.text)
    for entity in ids.get('polymer_entity_ids',[]):
        r=requests.get(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb}/{entity}',timeout=60); r.raise_for_status()
        (outdir/f'{pdb}.polymer{entity}.json').write_text(r.text)
        if entity=='1':
            (outdir/f'{pdb}.polymer.json').write_text(r.text)
        print(outdir/f'{pdb}.polymer{entity}.json',len(r.content))
    for entity in ids.get('non_polymer_entity_ids',[]):
        r=requests.get(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pdb}/{entity}',timeout=60); r.raise_for_status()
        (outdir/f'{pdb}.nonpolymer{entity}.json').write_text(r.text)
        print(outdir/f'{pdb}.nonpolymer{entity}.json',len(r.content))
    print(outdir/f'{pdb}.entry.json')
    print(outdir/f'{pdb}.cif.cif')
for comp in ['72Q','79A']:
    r=requests.get(f'https://data.rcsb.org/rest/v1/core/chemcomp/{comp}',timeout=60); r.raise_for_status()
    (outdir/f'{comp}.json').write_text(r.text)
    print(outdir/f'{comp}.json',len(r.content))
for acc in ['Q99814','P97481']:
    r=requests.get(f'https://rest.uniprot.org/uniprotkb/{acc}.json',timeout=60); r.raise_for_status()
    (outdir/f'UniProt_{acc}.json').write_text(r.text)
    print(outdir/f'UniProt_{acc}.json',len(r.content))
