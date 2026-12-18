import gzip,re,pandas as pd,io
text=gzip.open('analysis/data/GSE10283_family.soft.gz','rt').read()
for b in text.split('^SAMPLE = ')[1:]:
 h=b.splitlines()[0]
 if h not in ['GSM259669','GSM259670','GSM259705','GSM259706','GSM259729','GSM259730']:continue
 print('\n',h,re.search(r'^!Sample_title = (.*)',b,re.M).group(1))
 print('labels',re.search(r'^!Sample_label_ch1 = (.*)',b,re.M).group(1),'src',re.search(r'^!Sample_source_name_ch1 = (.*)',b,re.M).group(1), 'src2',re.search(r'^!Sample_source_name_ch2 = (.*)',b,re.M).group(1))
 buf=io.StringIO(b[b.index('!sample_table_begin')+20:b.index('!sample_table_sample') if '!sample_table_sample' in b else b.index('!sample_table_end')])
 print(pd.read_csv(buf,sep='\t').head(10).to_string(index=False))
 # examine a high quality common spot assumed direct ID=111 and ID=2674.
 print('target lines value')
 for line in b[b.index('ID_REF'):].splitlines():
  if line.startswith(('111\t','2674\t')):print(line)
