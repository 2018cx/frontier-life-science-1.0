import requests, json
URL="https://gnomad.broadinstitute.org/api/"
def gq(q):
    r=requests.post(URL, json={"query":q}, timeout=90)
    if r.status_code!=200: print(r.text[:500]); r.raise_for_status()
    return r.json()
for sym in ["SLC5A2","SLC5A1"]:
    q = '''{
      gene(gene_symbol:"%s", reference_genome:GRCh38) {
        symbol gene_id chrom start stop canonical_transcript_id
        gnomad_constraint {
          exp_lof exp_mis exp_syn obs_lof obs_mis obs_syn
          pli lof_z mis_z syn_z
          oe_lof oe_lof_lower oe_lof_upper oe_lof_percentile
          oe_mis oe_mis_lower oe_mis_upper flags
        }
      }
    }''' % sym
    d = gq(q)
    json.dump(d, open(f"gnomad/{sym}_gnomad.json","w"), indent=2)
    g=d['data']['gene']; c=g['gnomad_constraint']
    print('='*70); print(sym, g['gene_id'], f"{g['chrom']}:{g['start']}-{g['stop']}")
    for k in ['exp_lof','obs_lof','pli','lof_z','oe_lof','oe_lof_lower','oe_lof_upper','oe_lof_percentile','exp_mis','obs_mis','mis_z','oe_mis','oe_mis_lower','oe_mis_upper']:
        print(f"  {k:18s} {c[k]}")
    print('  flags:', c['flags'])
