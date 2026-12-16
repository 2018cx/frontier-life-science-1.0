from pathlib import Path
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB import MMCIFParser
from Bio.SeqUtils import seq1
from Bio.Align import PairwiseAligner
from scipy.spatial.distance import cdist
import numpy as np
A=Path(__file__).parent; full=''.join((A/'HER2.fasta').read_text().splitlines()[1:]); parser=MMCIFParser(QUIET=True,auth_residues=False)

def read(p,her,ab):
 q=MMCIF2Dict(str(A/f'{p}.cif')); st=parser.get_structure(p,str(A/f'{p}.cif'))[0]; poly={c:s.replace('\n','') for cs,s in zip(q['_entity_poly.pdbx_strand_id'],q['_entity_poly.pdbx_seq_one_letter_code_can']) for c in cs.split(',')};
 al=PairwiseAligner();al.mode='global';al.match_score=2;al.mismatch_score=-4;al.open_gap_score=-12;al.extend_gap_score=-1;al.end_gap_score=0; align=al.align(full,poly[her])[0]; mp={k+1:j+1 for rr,ss in zip(*align.aligned) for j,k in zip(range(*rr),range(*ss))};
 atoms=lambda cs:[a for c in cs for r in st[c] if r.id[0]==' ' for a in r if a.element not in ['H','D']]; aa=atoms(ab);bb=atoms(her);d=cdist([a.coord for a in aa],[b.coord for b in bb]); sites={mp[b.parent.id[1]] for j,b in enumerate(bb) if d[:,j].min()<=4 and b.parent.id[1] in mp};
 print(p,[q.get(k) for k in ['_exptl.method','_em_3d_reconstruction.resolution','_database_2.database_id','_database_2.database_code','_em_3d_fitting_list.pdb_entry_id']]);print(p,'footprint',len(sites),sorted(sites)); return sites,poly
x,pr=read('1N8Z','C','AB');
for p,h,ab,ct in [('6OGE','A','DE','BC'),('8Q6J','E','AB','CD')]:
 z,pp=read(p,h,ab); n,_=read(p,h,ct);
 print(p,'exact first 110 residues identity (L,H)',[pr[c][:110]==pp[d][:110] for c,d in zip('AB',ab)],'trastuzumab overlap',len(x&z),len(x|z),'pertuzumab overlap with 1N8Z',len(x&n))
