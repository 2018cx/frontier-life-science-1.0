import gzip, json
out = {}
for label, fn in [('asthma', 'GSE94335_bud_asthma.gz'), ('non_asthma', 'GSE94335_bud_nonasthma.gz')]:
    with gzip.open('/app/analysis/data/' + fn, 'rt') as h:
        hdr = h.readline().rstrip('\n').split()
        for line in h:
            a = line.rstrip('\n').split()
            if len(a) == len(hdr) and a[-1] == 'ADRB2':
                col = {k: i for i, k in enumerate(hdr)}
                out[label] = {
                    'transcript_id': a[col['target_id']],
                    'p': float(a[col['pval']]),
                    'q': float(a[col['qval']]),
                    'beta': float(a[col['b']]),
                    'se': float(a[col['se_b']]),
                    'mean_obs': float(a[col['mean_obs']]),
                }
                break
print(json.dumps(out, indent=2))
json.dump(out, open('/app/analysis/output/GSE94335_ADRB2_budesonide.json', 'w'), indent=2)
