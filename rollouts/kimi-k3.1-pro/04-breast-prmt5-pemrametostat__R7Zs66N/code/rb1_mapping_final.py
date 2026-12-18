from Bio.PDB import MMCIFParser,Polypeptide
from Bio import pairwise2
from Bio.Data.IUPACData import protein_letters_3to1
import requests,numpy as np,json,pathlib,csv,gzip
s=MMCIFParser(QUIET=True).get_structure('9mgl','/app/analysis/structure_9mgl/9MGL.cif')
observed=''.join(ThreeLetterToOneLetter[r.resname][0] for r in s[0]['A'] if r.id[0]==' ')
up=requests.get('https://rest.uniprot.org/uniprotkb/O14744.fasta',timeout=60).text
print('UNIPROT_HEAD',up[:200]);seq=''.join(up.splitlines()[1:]);obs_miSeq=observed[observed.find('DAAMAV'):]
p=pairwise2.align.localms(seq,''.join(obs_miSeq),2,-.5,-1,-0.05,one_alignment_only=True)[0]
a,b=p.seqA,p.seqB;n=0;hits=[]
for i,(x,y) in enumerate(zip(a,b)):
 if x!='-':
  if y==x:hits.append(i+1)
for authres in [309,444,580,577,578,327,435]:
 modeled=s[0]['A'][authres];aa=ThreeLetterToOneLetter(modeled.resname)
 unipos=[i for i,(x,y) in enumerate(zip(a,b),1) if y==aa]
 rank=[idx for idx,(x,y) in enumerate(zip(a,b)) if y==aa]
 # residue current mapping by nearest ordered occurrence; parse alignment string contiguous protein model mapping if model contains tags reconstruction
 occ=[]
 for i,(x,y) in enumerate(zip(a,b)):
  if y!='-':occ.append((i,x,y))
 # only modeled native residues, five of Nterminal may be skipped; positions matching to nearby target
 usable=sum(1 for auth in range(19,authres+1) if (' ',auth,' ') in s[0]['A'])
 nativep=hits[authres-1-18] if hits else None
print('ALIGNLen',len(a),p.score,'FIRST',hits[:20],'authmapshift',nativep,'MODELOBS',obs_miSeq[:20])
python_audit=[]
aa_numbers=[i for i,r in enumerate(s[0]['A']) if r.id[0]==' ']
print('FIRSTAUTH',[(r.resname,r.id[1]) for r in s[0]['A'] if r.id[0]==' '][:15]);print('LASTAUTH',[(r.resname,r.id[1]) for r in s[0]['A'] if r.id[0]==' '][-8:])
# explicit dynamic program mapping by ordered modeled residues to UniProt substring without artifact tags
native_start=seq.find('AAMAV');obs_seq=''.join(ThreeLetterToOneLetter(x.resname) for x in s[0]['A'] if x.id[0]==' ' and x.id[1]>=13)
align=pairwise2.align.globalmx(observed[observed.find('DAAMAV')-1:],seq[len(seq)-len(obs_miSeq):],2,0)
print(forwardis:=('MODELDIRECT',seq[observed.find('AAMAV')-8:observed.find('AAMAV')]))
# exact independent builder dynamic is ungapped except Nterminal / insert seq so using observed residues start =9, author residues 1,13,..637
canonical_model={}
for i in range(8,len(observed)):
 molid=aa_numbers[i];can=i-7;canonical_model[molid]=can
print('AUTHOR_MAP',[(x,canonical_model.get(x),s[0]['A'][x].resname,seq[canonical_model.get(x,0)-1] if canonical_model.get(x,0)>0 else None) for x in [309,444,580,577,578,327,435]])
assert all(seq[canonical_model[x]-1]==ThreeLetterToOneLetter[s[0]['A'][x].resname][0] for x in [309,444,580,577,578,327,435])
print('spansion canonical allmatch',len([i for i in range(8,len(observed)) if seq[i-7-1]==observed[i]]),len(observed)-8)
