from pathlib import Path
import json
import pandas as pd
from scipy.stats import mannwhitneyu, norm

root = Path('/app/analysis')
for gene in ['ACLY','ACSS1','ACSS2']:
    series = {}
    for tissue in ['Liver','Muscle_Skeletal']:
        hits = json.load(open(root / f'data/gtex/{gene}_expression.json'))['data']
        series[tissue] = next(x['data'] for x in hits if x['tissueSiteDetailId']==tissue)
    stat, p = mannwhitneyu(series['Liver'], series['Muscle_Skeletal'], alternative='two-sided')
    ratio = pd.Series(series['Liver']).median() / pd.Series(series['Muscle_Skeletal']).median()
    print(gene, 'liver/muscle median ratio', ratio, 'Mann Whitney', stat, p)
for pdb, component in [('6O0H','LBG'),('9R90','W1K')]:
    url = f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pdb}/2'
    import requests
    response = requests.get(url, timeout=30)
    print('PDB nonpolymer', pdb, response.status_code, response.text[:1200])
    (root / f'data/pdb/{pdb}_ligand_entity2.json').write_text(response.text)
