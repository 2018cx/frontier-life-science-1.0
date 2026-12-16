#!/usr/bin/env python3
"""Extract target-gene probes and sample metadata from a GEO family SOFT file."""
import sys,gzip,csv,re,os,json
outdir='/app/analysis/tables'; os.makedirs(outdir,exist_ok=True)
for path in sys.argv[1:]:
    acc=os.path.basename(path).split('_')[0]
    opener=gzip.open if path.endswith('.gz') else open
    targets=['TNIK','COL1A1','COL1A2','COL3A1','ACTA2','CCN2','FN1','POSTN','CTHRC1']
    probes={}; probe_symbol={}; samples=[]; cur=None; section=None; table=[]; platform_header=None
    with opener(path,'rt',errors='replace',newline='') as fh:
      for line in fh:
        line=line.rstrip('\r\n')
        if line=='!platform_table_begin': section='platform'; table=[]; continue
        if line=='!platform_table_end':
          section=None
          if table:
            platform_header=next(csv.reader([table[0]],delimiter='\t'))
            symcols=[i for i,x in enumerate(platform_header) if x.strip().lower().replace('_',' ') in ('gene symbol','symbol')]
            for row in csv.reader(table[1:],delimiter='\t'):
              for i in symcols:
                if i<len(row):
                  syms=[v.strip() for v in row[i].split('///')]
                  hit=[x for x in syms if x in targets]
                  if hit:
                    probes[row[0]]=row; probe_symbol[row[0]]=hit[0]; break
          continue
        if line=='!sample_table_begin': section='sample'; table=[]; continue
        if line=='!sample_table_end':
          section=None
          if cur is not None and table:
            hdr=next(csv.reader([table[0]],delimiter='\t')); vi=hdr.index('VALUE') if 'VALUE' in hdr else 1
            for row in csv.reader(table[1:],delimiter='\t'):
              if row and row[0] in probes: cur['values'][row[0]]=float(row[vi])
          continue
        if section:
          table.append(line); continue
        if line.startswith('^SAMPLE = '):
          cur={'geo_accession':line.split('=',1)[1].strip(),'characteristics':[],'values':{}}; samples.append(cur); continue
        if cur is not None and line.startswith('!Sample_'):
          m=re.match(r'^!Sample_(\S+)\s*=\s*(.*)$',line)
          if m:
            k,v=m.groups()
            if k=='characteristics_ch1': cur['characteristics'].append(v)
            elif k in ('title','source_name_ch1','platform_id','data_processing','description'): cur[k]=v
    with open(os.path.join(outdir,acc+'_TNIK_microarray.tsv'),'w') as fh:
      cols=['geo_accession','title','source_name_ch1','characteristics','gene_symbol','probe_id','value','platform_id']
      fh.write('\t'.join(cols)+'\n')
      for s in samples:
        for p,v in s['values'].items():
          fh.write('\t'.join([s['geo_accession'],s.get('title',''),s.get('source_name_ch1',''),' | '.join(s['characteristics']),probe_symbol[p],p,str(v),s.get('platform_id','')])+'\n')
    json.dump({'probes':{k:{platform_header[i]:(v[i] if i<len(v) else '') for i in range(len(platform_header))} for k,v in probes.items()},'probe_symbol':probe_symbol,'n_samples':len(samples)},open(os.path.join(outdir,acc+'_TNIK_microarray.json'),'w'),indent=1)
    print(acc,'probes',list(probes),'samples',len(samples),'values',sum(len(s['values']) for s in samples))
