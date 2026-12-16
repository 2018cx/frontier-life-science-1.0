from Bio.PDB import MMCIFParser, Polypeptide
from Bio.SeqUtils import seq1
from Bio import pairwise2
from Bio.Align import substitution_matrices
import requests
st=MMCIFParser(QUIET=True).get_structure('x','/app/analysis/structures/7W80.cif')
seq=''.join(seq1(r.resname,custom_map={'MSE':'M'}) for r in st[0]['B'] if r.id[0]==' ')
h=requests.get('https://rest.uniprot.org/uniprotkb/Q99814.fasta').text.splitlines()[1:]
human=''.join(h)
# local align human HIF2 sequence vs deposited chain
al=pairwise2.align.localms(human,seq,2,-1,-.5,-.1,one_alignment_only=True)[0]
print('chain B length',len(seq),'human length',len(human),'local alignment score',al.score)
print(pairwise2.format_alignment(*al)[:1000])
