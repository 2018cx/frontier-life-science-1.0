from Bio import SeqIO, Align
from Bio.Align import substitution_matrices
from pathlib import Path
from collections import Counter
import csv, json
ROOT=Path('/app'); raw=ROOT/'data/raw'; out=ROOT/'analysis/tables'; out.mkdir(parents=True,exist_ok=True)
# PDB crystal constructs and short/truncated records are excluded from this natural-sequence set.
# Using modal full-length sequences for structural numbering; align every sequence back to its own reference.
ref_ids={'A':('pdb|9V8V|D',716),'B':('pdb|8RN8|D',726)}
positions={'A':[20,21,24,26,34,37,38,41,80,108,119,120,130,134],
           'B':[20,21,24,26,34,37,38,41,81,109,120,121,131,135]}
summary={}; freq_rows=[]
for virus,(refid,expected_length) in ref_ids.items():
 records=list(SeqIO.parse(raw/f'influenza_{virus}_pa.fasta','fasta'))
 refrec=next(r for r in records if r.id==refid); ref=str(refrec.seq)
 # Keep full-length GenBank/RefSeq protein records only; omit PDB constructs and tags.
 selected=[str(r.seq).upper() for r in records if not r.id.startswith('pdb|') and len(r.seq)==expected_length and set(str(r.seq).upper())<=set('ACDEFGHIKLMNPQRSTVWY')]
 unique=sorted(set(selected))
 aligner=Align.PairwiseAligner()
 aligner.mode='global'; aligner.substitution_matrix=substitution_matrices.load('BLOSUM62'); aligner.open_gap_score=-10; aligner.extend_gap_score=-0.5
 counts={p:Counter() for p in positions[virus]}; mapped={p:0 for p in positions[virus]}
 for seq in unique:
  aln=aligner.align(ref,seq)[0]
  ix=aln.indices
  # map each ungapped reference position to sequence position through alignment columns
  for p in positions[virus]:
   cols=[k for k,x in enumerate(ix[0]) if x==p-1]
   if len(cols)!=1:continue
   q=ix[1][cols[0]]
   if q>=0:
    aa=seq[q]; counts[p][aa]+=1; mapped[p]+=1
 for p in positions[virus]:
  total=mapped[p]; top=counts[p].most_common()
  refaa=ref[p-1]
  freq_rows.append({'virus':virus,'position':p,'ref_aa':refaa,'n_unique_full_length':total,'ref_aa_n':counts[p][refaa],'ref_aa_pct':round(100*counts[p][refaa]/total,3) if total else None,'residue_counts':';'.join(f'{aa}:{n}' for aa,n in top)})
 # exact sequence identity to modal reference (sequence-cluster balanced, not isolate-weighted)
 ident=sum(1 for a,b in zip(ref,refrec.seq) if a==b)/len(ref)
 summary[virus]={'all_records_in_search':len(records),'expected_length':expected_length,'nonpdb_full_length_records':len(selected),'unique_sequences_after_exact_dedup':len(unique),'reference_record':refid,'reference_len':len(ref),'positions':{str(p):dict(reference_aa=ref[p-1],counts=dict(counts[p]),n=mapped[p],reference_fraction=counts[p][ref[p-1]]/mapped[p] if mapped[p] else None) for p in positions[virus]}}
with (out/'pa_natural_residue_frequencies.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=freq_rows[0].keys());w.writeheader();w.writerows(freq_rows)
(out/'pa_natural_sequence_summary.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))
print('\nFrequency table:')
for x in freq_rows:print(x)
