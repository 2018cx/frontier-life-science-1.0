import sys,requests,json
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
q='''query { gene(gene_symbol:"TTR", reference_genome:GRCh38) { gene_id symbol name chrom start stop canonical_transcript_id gnomad_constraint { exp_lof obs_lof oe_lof oe_lof_lower oe_lof_upper pLI exp_mis obs_mis oe_mis oe_mis_lower oe_mis_upper exp_syn obs_syn oe_syn oe_syn_lower oe_syn_upper lof_z mis_z syn_z flags } } }'''
r=requests.post('https://gnomad.broadinstitute.org/api',json={'query':q},timeout=60); print(r.status_code,r.text); open('/app/data/raw/gnomad_ttr_constraint.json','w').write(r.text)
