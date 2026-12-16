import re,sys,os,pandas as pd
fn=sys.argv[1]
s=open(fn,errors='ignore').read()
blocks=s.split('^SAMPLE = ')[1:]
rows=[]
for b in blocks:
 acc=b.split('\n')[0].strip(); title=re.search(r'!Sample_title = (.*)',b); chars=re.findall(r'!Sample_characteristics_ch1 = (.*)',b)
 # table
 m=re.search(r'!sample_table_begin\n(.*?)!sample_table_end',b,re.S)
 if not m: continue
 lines=m.group(1).strip().split('\n'); header=lines[0].split('\t'); data=[]
 for l in lines[1:]:
  p=l.split('\t');
  if len(p)>=2: data.append(p)
 d=pd.DataFrame(data,columns=header[:max(len(x) for x in data)])
 d['gsm']=acc; d['title']=title.group(1) if title else ''; d['chars']='; '.join(chars)
 rows.append(d)
out=pd.concat(rows,ignore_index=True)
out.to_csv(sys.argv[2],sep='\t',index=False)
print(out.shape,out.columns.tolist()); print(out.groupby(['gsm','title','chars']).size())
