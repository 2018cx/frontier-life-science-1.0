import pathlib,gzip,csv,io,re,json
p=pathlib.Path('/app/data/GSE270837')
rows=[];qc=[]
for f in sorted((p/'raw').glob('*.RCC.gz')):
 group='HAE' if 'HAE' in f.name else 'healthy'
 count_rows=list(csv.DictReader(io.StringIO(gzip.open(f,'rt').read().split('<Code_Summary>\n')[1].split('\n</Code_Summary>')[0])))
 end=[int(r['Count']) for r in count_rows if r['CodeClass'].startswith('Endogenous')]
 neg=[int(r['Count']) for r in count_rows if r['CodeClass']=='Negative']
 pos=[(r['Name'],int(r['Count'])) for r in count_rows if r['CodeClass']=='Positive']
 # linear fit for A-E 128 to .5 attomole and positive raw counts
 logpairs=[(float(re.search(r'\(([^)]+)\)',r['Name']).group(1)),int(r['Count'])) for r in count_rows if r['CodeClass']=='Positive' and float(re.search(r'\(([^)]+)\)',r['Name']).group(1))>=0.5]
 qc.append({'file':f.name,'group':group,'endogenous_rows':len(end),'endogenous_library_sum':sum(end),'negative_mean':sum(neg)/len(neg),'max_negative':max(neg),
            'positive_values':';'.join(r['Name']+':'+r['Count'] for r in count_rows if r['CodeClass']=='Positive')})
 rows.extend({'sample':f.name.split('_')[0],'group':group,'mirna':r['Name'].split('|')[0],'accession':r['Accession'],'raw_count':int(r['Count']),'code_class':r['CodeClass']} for r in count_rows if r['CodeClass'].startswith('Endogenous'))
with open('/app/analysis/hae_geo_raw_mirna_counts.tsv','w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter='\t');w.writeheader();w.writerows(rows)
with open('/app/analysis/hae_geo_qc.tsv','w') as f:
 w=csv.DictWriter(f,fieldnames=qc[0].keys(),delimiter='\t');w.writeheader();w.writerows(qc)
print('HAE raw counts rows',len(rows),'samples',len(qc))
print('probe names matching pathway candidates:',[r for r in rows if r['sample']=='GSM8353334' and any(w in r['mirna'].lower() for w in ['klkb1','serping','kininogen','bradykinin','kng'])])
print('Code classes:',set(r['code_class'] for r in rows))
print('QC summary: n',len(qc),'endogenous rows/sample',set(x['endogenous_rows'] for x in qc),
      'endogenous library range',min(x['endogenous_library_sum'] for x in qc),max(x['endogenous_library_sum'] for x in qc),
      'negative mean range',min(x['negative_mean'] for x in qc),max(x['negative_mean'] for x in qc),'max negative',max(x['max_negative'] for x in qc))
text=gzip.open(next(p.glob('GSE270837_family.soft.gz')),'rt').read()
pathlib.Path('/app/data/GSE270837_family.soft.txt').write_text(text)
for line in text.splitlines():
 if line.startswith('!Sample_characteristics') or line.startswith('!Sample_title') or line.startswith('!Sample_source_name'):
  print(line)
