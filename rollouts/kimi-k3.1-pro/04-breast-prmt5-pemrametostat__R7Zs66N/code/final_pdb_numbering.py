from Bio.PDB import MMCIFParser,Polypeptide
from Bio.Data.IUPACData import protein_letters_3to1
ThreeLetterToOneLetter=lambda name: protein_letters_3to1.get(name.title())[0]
from Bio.Data.IUPACData import protein_letters_3to1
from Bio import Align
import requests,json,pathlib
s=MMCIFParser(QUIET=True).get_structure('9mgl','/app/analysis/structure_9mgl/9MGL.cif')
poly=s[0]['A']
se1=''.join(ThreeLetterToOneLetter(x.resname) for x in poly if x.id[0]==' ')
fasts=requests.get('https://rest.uniprot.org/uniprotkb/O14744.fasta',timeout=30).text;targetseq=''.join(fasts.splitlines()[1:])
align=Align.PairwiseAligner();align.mode='local';align.match_score=2;align.mismatch_score=-1;align.open_gap_score=-5;align.extend_gap_score=-1
al=align.align(targetseq,se1)[0]
print('SCOREALIGN',al.score,bounds:=al.aligned)
mapout={}
for (bs,be),(ms,me) in zip(al.aligned[0],al.aligned[1]):
 for i,j in zip(range(bs,be),range(ms,me)):mapout[j]=i+1
rlist=[r for r in poly if r.id[0]==' ']
for authentic in [309,444,580,577,578,327,435]:
 ix=[k for k,r in enumerate(rlist) if r.id[1]==authentic][0]
 print(authentic,canonical:=mapout[ix],rlist[ix].resname,targetseq[canonical-1])
assert targetseq[mapout[443]-1]=='E',mapout[443]
assert targetseq[mapout[579]-1]=='F',mapout[579]
pathlib.Path('/app/analysis/structure_9mgl/final_numbering.json').write_text(json.dumps({'method':'Bio.Align local alignment of PDB chain A standard residues to O14744 full sequence','alignment_span':str(al.aligned),'pocket_author_numbers':[mapout[308],mapout[443],mapout[579]]},indent=2))
