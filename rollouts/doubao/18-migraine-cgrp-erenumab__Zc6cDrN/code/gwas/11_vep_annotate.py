import json, subprocess, os
os.chdir('/app/analysis')
rsids = ['rs3061019','rs1496162','rs7930346']
rows = []
for rs in rsids:
    f = f'vep/{rs}.json'
    if not os.path.exists(f):
        subprocess.run(['curl','-s','--http1.1','--retry','3','--max-time','90',
            f'https://rest.ensembl.org/vep/human/id/{rs}?content-type=application/json&hgvs=0&numbers=1','-o',f],check=True)
    d = json.load(open(f))[0]
    seen=set()
    if not d.get('transcript_consequences'):
        rows.append(dict(rsid=rs, coord=f"chr{d['seq_region_name']}:{d['start']}",
                         most_severe=d['most_severe_consequence'], gene='-', biotype='-',
                         terms=d['most_severe_consequence'], intron='-', distance_bp='-'))
    for t in d.get('transcript_consequences',[]):
        key=(t.get('gene_symbol'),','.join(t.get('consequence_terms',[])),str(t.get('intron')),str(t.get('distance')))
        if key in seen: continue
        seen.add(key)
        rows.append(dict(rsid=rs, coord=f"chr{d['seq_region_name']}:{d['start']}",
                         most_severe=d['most_severe_consequence'], gene=t.get('gene_symbol'),
                         biotype=t.get('biotype'), terms=','.join(t.get('consequence_terms',[])),
                         intron=str(t.get('intron')), distance_bp=str(t.get('distance'))))
import pandas as pd
out = pd.DataFrame(rows)
out.to_csv('/app/analysis/gwas/vep_lead_variants.tsv', sep='\t', index=False)
print(out.to_string(index=False))
