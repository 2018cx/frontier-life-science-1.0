from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import is_aa
from Bio.SeqUtils import seq1
from Bio import Align
import json,pandas as pd
uni=json.load(open('/app/analysis/data/uniprot_O94925.json'))['sequence']['value']
a=Align.PairwiseAligner();a.mode='local';a.match_score=2;a.mismatch_score=-1;a.open_gap_score=-10;a.extend_gap_score=-.5
rows=[]
for p in ['3UNW','3UO9','8SZJ','6LOX','9PIA']:
 s=MMCIFParser(QUIET=True).get_structure(p,f'/app/analysis/data/{p}.cif')
 ch=next(c for c in s.get_chains() if any(r.id[0]==' ' and is_aa(r,standard=True) for r in c))
 seq=''.join(seq1(r.resname) for r in ch if r.id[0]==' ' and is_aa(r,standard=True))
 al=a.align(uni,seq)[0];coords=al.coordinates
 rows.append({'pdb':p,'first_protein_chain':ch.id,'chain_residues':len(seq),'uniprot_aligned_min':int(coords[0].min())+1,'uniprot_aligned_max':int(coords[0].max()),'alignment_score':al.score})
pd.DataFrame(rows).to_csv('/app/analysis/output/GLS_O94925_PDB_uniprot_alignment.tsv',sep='\t',index=False)
print(pd.DataFrame(rows).to_string(index=False))
