import json,pathlib,requests,time

def get_json(url, params=None):
    last=None
    for attempt in range(10):
        try:
            r=requests.get(url,params=params,timeout=180);r.raise_for_status();return r.json()
        except Exception as exc:
            last=exc;time.sleep(min(2**attempt,30))
    raise RuntimeError(f'{url}: {last!r}')
OUT=pathlib.Path('/app/analysis/raw/genome');OUT.mkdir(parents=True,exist_ok=True)
genes=['AAK1','ACE2','CTSL','GAK','BMP2K','TMEM41B']
comp=str.maketrans('ACGTN','TGCAN')
def rc(seq):return seq.translate(comp)[::-1]
for gene in genes:
    info=get_json(f'https://rest.ensembl.org/lookup/symbol/homo_sapiens/{gene}',{'content-type':'application/json','expand':'0'});(OUT/f'{gene}_lookup.json').write_text(json.dumps(info,indent=2)+'\n')
    chrom=info['seq_region_name'];start=max(1,info['start']-10000);end=info['end']+10000
    region_path=OUT/f'{gene}_region.json'
    if region_path.exists():record=json.loads(region_path.read_text())
    else:
        record=get_json(f'https://rest.ensembl.org/sequence/region/human/{chrom}:{start}..{end}:1',{'content-type':'application/json'});region_path.write_text(json.dumps(record,indent=2)+'\n')
    sequence=record['seq'].upper();guides={}
    for strand,strand_seq in [('+',sequence),('-',rc(sequence))]:
        for i in range(len(strand_seq)-22):
            protospacer=strand_seq[i:i+20];pam=strand_seq[i+20:i+23]
            if 'N' in protospacer or len(protospacer)!=20 or not (pam[1:]=='GG'):continue
            if strand=='+':
                gstart=start+i;gend=gstart+19
            else:
                # Reverse-complement coordinate of the protospacer interval.
                gend=end-i;gstart=gend-19
            if gend<info['start'] or gstart>info['end']:continue
            guides[protospacer]={'strand':strand,'start':gstart,'end':gend,'pam':pam}
    with (OUT/f'{gene}_candidate_guides.tsv').open('w') as handle:
        handle.write('guide\tstrand\tstart\tend\tpam\n')
        for guide,values in sorted(guides.items()):handle.write(guide+'\t'+values['strand']+'\t'+str(values['start'])+'\t'+str(values['end'])+'\t'+values['pam']+'\n')
    print(gene,info['seq_region_name'],info['start'],info['end'],info['strand'],'candidate_guides',len(guides),flush=True)
    time.sleep(.2)
