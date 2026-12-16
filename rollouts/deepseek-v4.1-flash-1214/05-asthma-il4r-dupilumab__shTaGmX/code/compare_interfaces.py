import pandas as pd
S={}
for n in ['6wgl','1iar','3bpo']:
 d=pd.read_csv(f'/app/analysis/interface_{n}.tsv',sep='\t');d['key']=d.uniprot_pos.astype(str)+':'+d.resname;S[n]=set(d.key);print(n,len(S[n]),sorted(S[n]))
dup,il4,il13=S['6wgl'],S['1iar'],S['3bpo'];shared=il4&il13
for a,b,name in [(dup,il4,'dup-IL4'),(dup,il13,'dup-IL13'),(il4,il13,'IL4-IL13')]:
 i=a&b;print(name,len(i),'/',min(len(a),len(b)),'intersection',','.join(sorted(i)))
print('dup covers IL4∩IL13',len(dup&shared),'/',len(shared),','.join(sorted(dup&shared)))
print('shared',','.join(sorted(shared)))
