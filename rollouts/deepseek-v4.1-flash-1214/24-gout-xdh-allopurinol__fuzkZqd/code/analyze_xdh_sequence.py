import sys,requests;sys.path.insert(0,'/app/analysis');import net_tools;net_tools.arm()
from Bio import Align
seq={}
for acc in ['P47989','P80457']:
 t=requests.get(f'https://rest.uniprot.org/uniprotkb/{acc}.fasta',timeout=30).text;seq[acc]=''.join(t.splitlines()[1:]);open(f'/app/data/raw/uniprot_{acc}.fasta','w').write(t);print(acc,len(seq[acc]))
a=Align.PairwiseAligner();a.mode='global';a.match_score=2;a.mismatch_score=-1;a.open_gap_score=-10;a.extend_gap_score=-0.5
al=a.align(seq['P47989'],seq['P80457'])[0]
s1,s2=al[0],al[1];ident=sum(x==y and x!='-' for x,y in zip(s1,s2));print('aligned length',len(s1),'identity',ident/len(s1))
