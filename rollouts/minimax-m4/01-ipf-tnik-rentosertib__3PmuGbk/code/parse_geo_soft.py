#!/usr/bin/env python3
"""Parse GEO SOFT (family/full/brief) metadata into one sample TSV and one JSON summary."""
import sys,re,json,os,gzip
root='/app/data/raw/geo'; outdir='/app/analysis/tables'; os.makedirs(outdir,exist_ok=True)
series_re=re.compile(r'^!Series_(\S+)\s*=\s*(.*)$')
sample_re=re.compile(r'^!Sample_(\S+)\s*=\s*(.*)$')
for path in sys.argv[1:]:
    acc=os.path.basename(path).split('_')[0]
    series={}; samples=[]; cur=None; in_table=False
    opener=gzip.open if path.endswith('.gz') else open
    with opener(path,'rt',errors='replace') as fh:
      for raw in fh:
        line=raw.rstrip('\r\n')
        if line.startswith('!sample_table_begin'): in_table=True; continue
        if line.startswith('!sample_table_end'): in_table=False; continue
        if in_table: continue
        if line.startswith('^SAMPLE = '):
          cur={'geo_accession':line.split('=',1)[1].strip(),'characteristics':[],'supplementary_file':[],'series_id':[],'description':[],'data_processing':[]}; samples.append(cur); continue
        m=sample_re.match(line)
        if m and cur is not None:
          key,val=m.group(1),m.group(2)
          if key=='characteristics_ch1': cur['characteristics'].append(val)
          elif key in ('supplementary_file','series_id','description','data_processing'): cur[key].append(val)
          elif key in ('title','source_name_ch1','organism_ch1','platform_id','type','data_row_count','status','submission_date','last_update_date'): cur[key]=val
          continue
        m=series_re.match(line)
        if m:
          key,val=m.group(1),m.group(2)
          if key in ('title','summary','overall_design','type','platform_id','status','submission_date','last_update_date','geo_accession'): series.setdefault(key,[]).append(val)
          elif key=='supplementary_file': series.setdefault(key,[]).append(val)
    with open(os.path.join(outdir,acc+'_samples.tsv'),'w') as fh:
      cols=['geo_accession','title','source_name_ch1','organism_ch1','platform_id','type','characteristics','description','data_processing','supplementary_file','series_id']
      fh.write('\t'.join(cols)+'\n')
      for s in samples:
        vals=[]
        for c in cols:
          v=s.get(c,'')
          if isinstance(v,list): v=' | '.join(v)
          vals.append(str(v).replace('\t',' ').replace('\n',' '))
        fh.write('\t'.join(vals)+'\n')
    json.dump({'series':series,'n_samples':len(samples)},open(os.path.join(outdir,acc+'_series.json'),'w'),indent=1)
    print(acc,len(samples),series.get('title'))
