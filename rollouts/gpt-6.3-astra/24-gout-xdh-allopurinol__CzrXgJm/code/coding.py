from Bio import SeqIO
from Bio.Seq import Seq
import json,math
from regions import lo
ex=json.load(open('exons.json'));t=ex['Translation'];cds=SeqIO.read('cds.fa','fasta').seq;prot=SeqIO.read('human.fa','fasta').seq
coords=[i for r in ex['Exon'] for i in range(r['end'],r['start']-1,-1) if t['start']<=i<=t['end']];print(len(coords),len(cds),cds.translate().rstrip('*')==prot);assert cds.translate().rstrip('*')==prot
fin={(int(x[1]),*x[2:4]):x for x in (l.strip().split('\t') for l in open('fin31557187.tsv'))};count=0
for x in map(str.split,open('pan31557187.tsv')):
 p=int(x[1]);ref,alt=x[2:4]
 if p not in coords or len(ref)!=1 or len(alt)!=1 or x[37]!='false':continue
 i=coords.index(p);assert cds[i]==Seq(ref).complement();j=i//3*3;cod=cds[j:j+3];mut=cds[j:i]+Seq(alt).complement()+cds[i+1:j+3];y=fin.get((lo.convert_coordinate('chr2',p-1)[0][1]+1,ref,alt));count+=1
 print(p,ref,alt,cod,mut,str(cod.translate())+str(j//3+1)+str(mut.translate()),x[13],x[19],x[25],x[31],(y[4],y[8:11]) if y else None)
print('coding count',count)
