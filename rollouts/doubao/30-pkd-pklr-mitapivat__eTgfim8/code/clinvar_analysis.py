import pysam, json, re, collections, os
RES='/app/proof/results'; os.makedirs(RES,exist_ok=True)
tf=pysam.TabixFile('/app/data/clinvar.vcf.gz')
rows=list(tf.fetch('1',155289265-1,155301443))
def info_dict(s):
    d={}
    for kv in s.split(';'):
        if '=' in kv:
            k,v=kv.split('=',1); d[k]=v
        else: d[kv]=True
    return d
recs=[]
for line in rows:
    f=line.split('\t'); chrom,pos,vid,ref,alt=f[:5]; info=info_dict(f[7])
    genes=info.get('GENEINFO','')
    # keep records whose primary gene is PKLR
    if not genes.split('|')[0].startswith('PKLR'): continue
    recs.append({'pos':int(pos),'id':vid,'ref':ref,'alt':alt,'info':info})
print('records mapped primarily to PKLR:', len(recs))

def norm_sig(s):
    s=s.replace('_',' ').lower()
    return s
sig_counter=collections.Counter()
pldn=collections.Counter()
for r in recs:
    sig=r['info'].get('CLNSIG','')
    sig_counter[sig]+=1
    dn=r['info'].get('CLNDN','')
    if 'Pathogenic' in sig:
        pldn[dn]+=1
print('\nCLNSIG counts:')
for k,v in sig_counter.most_common(): print(f'  {v:4d}  {k}')
# disease names among all records
dn_counter=collections.Counter(r['info'].get('CLNDN','') for r in recs)
print('\nTop disease names:')
for k,v in dn_counter.most_common(12): print(f'  {v:4d}  {k[:90]}')
# PKD-focused subset: disease name contains pyruvate kinase deficiency
dn=lambda r: r['info'].get('CLNDN','').lower()
pkd=[r for r in recs if ('pyruvate_kinase' in dn(r)) or ('pklr-related' in dn(r))]
pkd_strict=[r for r in recs if 'pyruvate_kinase' in dn(r)]
print('\nrecords whose condition includes pyruvate kinase deficiency:', len(pkd))
pkd_sig=collections.Counter(r['info'].get('CLNSIG','') for r in pkd)
for k,v in pkd_sig.most_common(): print(f'  {v:4d}  {k}')
# consequence distribution among P/LP in PKD set
def is_plp(sig): return sig in ('Pathogenic','Likely_pathogenic','Pathogenic/Likely_pathogenic')
plp=[r for r in pkd if is_plp(r['info'].get('CLNSIG',''))]
print('\nP/LP PKD records:', len(plp))
cons=collections.Counter()
for r in plp:
    mc=r['info'].get('MC','')
    cs=[x.split('|')[1] if '|' in x else x for x in mc.split(',')] if mc else ['(none)']
    cons[cs[0]]+=1
for k,v in cons.most_common(): print(f'  {v:4d}  {k}')
# origin
origin=collections.Counter(r['info'].get('ORIGIN','?') for r in plp)
print('\nORIGIN of P/LP (1=Germline,2=Somatic,...):', dict(origin))
# review status
rev=collections.Counter(r['info'].get('CLNREVSTAT','?') for r in plp)
print('review status P/LP:')
for k,v in rev.most_common(): print(f'  {v:4d}  {k}')
# variant type
vt=collections.Counter(r['info'].get('CLNVC','?') for r in plp)
print('variant class P/LP:', dict(vt))
# unique positions/alleles
print('\ndistinct P/LP variant alleles:', len({(r['pos'],r['ref'],r['alt']) for r in plp}))
print('P/LP with rsID:', sum(1 for r in plp if 'RS=' in r['info']))
# benign/likely benign count in PKD
lb=[r for r in pkd if r['info'].get('CLNSIG','') in ('Benign','Likely_benign','Benign/Likely_benign')]
print('Benign/LB PKD records:', len(lb))
vus=[r for r in pkd if r['info'].get('CLNSIG','')=='Uncertain_significance']
print('VUS PKD records:', len(vus))
# save
out={'n_pklr_records':len(recs),'all_sig':dict(sig_counter),'pkd_records':len(pkd),'pkd_strict_pyruvate_kinase':len(pkd_strict),
     'pkd_sig':dict(pkd_sig),'plp_n':len(plp),'plp_consequences':dict(cons),
     'plp_origin':dict(origin),'plp_review':dict(rev),'plp_variant_class':dict(vt),
     'plp_distinct_alleles':len({(r['pos'],r['ref'],r['alt']) for r in plp}),
     'plp_with_rs':sum(1 for r in plp if 'RS=' in r['info']),
     'benign_n':len(lb),'vus_n':len(vus)}
json.dump(out, open(f'{RES}/clinvar_summary.json','w'), indent=1)
# save PLP rows for gnomAD cross-reference and protein mapping
with open(f'{RES}/plp_variants.tsv','w') as fh:
    fh.write('pos\tref\talt\tsig\tconsequence\tRS\tCLNHGVS\tCLNREVSTAT\n')
    for r in sorted(plp,key=lambda x:x['pos']):
        i=r['info']; mc=i.get('MC','').split(',')[0]
        fh.write(f"{r['pos']}\t{r['ref']}\t{r['alt']}\t{i.get('CLNSIG')}\t{mc}\t{i.get('RS','')}\t{i.get('CLNHGVS','')}\t{i.get('CLNREVSTAT','')}\n")
print('\nsaved', f'{RES}/plp_variants.tsv')
