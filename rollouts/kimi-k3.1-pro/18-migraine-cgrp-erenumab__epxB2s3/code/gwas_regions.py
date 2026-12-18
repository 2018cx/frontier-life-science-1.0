"""Extract prespecified 1-Mb migraine windows and matching chromosome-wide controls."""
import gzip, csv, json, os, math, time
from scipy.stats import scoreatpercentile
ROOT='/app/data/raw/'
FILES={
    'Choquet_multiethnic_GERA_UKB':'GCST90000016.h.tsv.gz',
    'Zorina_European_UKB':'GCST90129450.h.tsv.gz',
    'Backman_European_UKB':'GCST90077745_EUR.h.tsv.gz',
}
REGIONS={
    'CALCA_region':('11',14966622-500000,14972357+500000),
    'CALCRL_region':('2',187341946-500000,187448506+500000),
    'RAMP1_region':('2',237858893-500000,237923438+500000),
}
for study,file in FILES.items():
    start=time.time()
    with gzip.open(ROOT+file,'rt') as f:
        header=f.readline().rstrip('\n').split('\t')
        ix={x:i for i,x in enumerate(header)}
        rows={k:[] for k in REGIONS}
        controls=[]; sig=[]; n=0; chr_counts={}; chr_sig={}
        poscol='base_pair_location'
        counter=0
        for line in f:
            x=line.rstrip('\n').split('\t');n+=1
            ch=x[ix['chromosome']].replace('chr','')
            if ch not in ['1','2','11']:continue
            try:
                pos=int(x[ix[poscol]]);p=float(x[ix['p_value']])
            except (ValueError,IndexError):continue
            if not (0<p<=1):continue
            eafcol=ix.get('effect_allele_frequency')
            try:eaf=float(x[eafcol])
            except: eaf=None
            out={'chromosome':ch,'position':pos,'p_value':p,'variant_id':x[ix.get('variant_id',-1)],'rsid':x[ix.get('rsid',-1)],'effect_allele':x[ix['effect_allele']],'other_allele':x[ix['other_allele']], 'eaf':eaf}
            for key in ['beta','odds_ratio','standard_error']:
                if key in ix:
                    try:out[key]=float(x[ix[key]])
                    except:out[key]=x[ix[key]]
            if eaf is not None and .01<=eaf<=.99:
                out['maf']=min(eaf,1-eaf)
                if len(out['rsid'])>0 and out['rsid'].startswith('rs'):
                    # every 10th CHR1/2 common, identified SNP is a pre-data positional null sample
                    if ch=='1' and counter%10==0:controls.append(out)
                    counter+=1
            for k,(region,a,b) in REGIONS.items():
                if ch==region and a<=pos<=b:rows[k].append(out)
            if p<5e-8:sig.append(out)
            counter+=1
    os.makedirs('/app/analysis/tables',exist_ok=True)
    for region,values in rows.items():
        values.sort(key=lambda x:x['p_value'])
        dest='/app/analysis/tables/'+file.split('.')[0]+'_'+region+'.tsv'
        with open(dest,'w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=sorted(set().union(*(v.keys() for v in values)) if values else ['chromosome']),delimiter='\t',extrasaction='ignore');w.writeheader();w.writerows(values)
    json.dump({'study':study,'file':file,'header':header,'rows':n,'window_counts':{k:len(v) for k,v in rows.items()},'genome_wide_significant_1_2_11':len(sig),'control_count':len(controls)},open('/app/analysis/tables/'+file.split('.')[0]+'_manifest.json','w'),indent=2)
    json.dump(controls,open('/app/analysis/tables/'+file.split('.')[0]+'_chr1_controls.json','w'))
    print(json.dumps({'study':study,'total_rows':n,'window_counts':{k:len(v) for k,v in rows.items()},'controls':len(controls),'sig':len(sig),'minima':{k:v[0] if v else None for k,v in rows.items()},'seconds':round(time.time()-start,1)}),flush=True)
