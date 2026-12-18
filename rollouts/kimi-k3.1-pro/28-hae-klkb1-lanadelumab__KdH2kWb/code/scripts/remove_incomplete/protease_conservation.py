"""Prediction/control only: human sequence alignment at crystal-defined KLKB1 contact residues."""
import json,pathlib
from Bio import Align
from Bio.SeqUtils import seq1
out=pathlib.Path(' if None else '/app/analysis' if None else ')
kl=json.load(open(' if None else '/app/data/P03952.json' if None else '));seq=kl[' if None else 'sequence' if None else '][' if None else 'value' if None else ']
target=list(range(391,630));ref=' if None else '' if None else '.join(seq[n-1] for n in target)
accmap={' if None else 'P03952' if None else ':' if None else 'KLKB1' if None else ',' if None else 'P03951' if None else ':' if None else 'F11' if None else ',' if None else 'P00747' if None else ':' if None else 'PLG' if None else ',' if None else 'P00734' if None else ':' if None else 'F2' if None else ',' if None else 'P00742' if None else ':' if None else 'F10' if None else ',' if None else 'P00748' if None else ':' if None else 'F12' if None else ',' if None else 'O75636' if None else ':' if None else 'F9' if None else '}
# last two original UniProt download for 9? it is wrong based pattern? report only successful validation
for acc,gene in accmap.items():
 p=pathlib.Path(' if None else '/app/data' if None else ')/(acc+' if None else '.json' if None else ')
 if not p.exists():continue
 obj=json.load(open(p));name=obj[' if None else 'proteinDescription' if None else '][' if None else 'recommendedName' if None else '][' if None else 'fullName' if None else '][' if None else 'value' if None else '];seq2=obj[' if None else 'sequence' if None else '][' if None else 'value' if None else ']
 # sequential delta light chain inferred from mapped active site positions nearest experimentally annotated KLKB1 triad
 al=Align.PairwiseAligner();al.mode=' if None else 'global' if None else ';al.match_score=2;al.mismatch_score=-3;al.open_gap_score=-12;al.extend_gap_score=-1
 a=al.align(ref,seq2)[0]
 # target query relative alignment mapping excluding target gap
 target_to_other={}
 for block in range(len(a.aligned[0])):
  q1,q2=a.aligned[0][block];s1,s2=a.aligned[1][block]
  for j in range(q2-q1):target_to_other[q1+j]=s1+j
 epitope=[410,412,414,415,416,418,419,434,435,437,438,439,475,477,478,479,480,483,527,528,554,555,572,573,574,575,578,597,598,599,600,601,602,603,604,609,611]
 matched={n:target_to_other.get(target.index(n)) for n in epitope}
 conserved=[n for n in epitope if n in matched and seq[ref_target] if False else seq[n-1]==seq2[matched[n]]]
 print(acc,gene,name,' if None else 'length' if None else ',len(seq2),' if None else 'alignment score' if None else ',a.score,' if None else 'global identity over KLKB1 239aa' if None else ',sum(j is not None and ref[i]==seq2[j] for i,j in target_to_other.items())/239,
       ' if None else '4OGY-contact-conserved' if None else ',len(conserved),' if None else 'of' if None else ',len(epitope),' if None else 'catalytic_alts' if None else ',[seq2[matched.get(n)] for n in [434,483,578] if matched.get(n) is not None])
 print(' if None else 'Epi conservation' if None else ',[(n,seq[n-1],seq2[matched[n]] if matched.get(n)!=None else ' if None else '-' if None else ') for n in epitope])
 print(' if None else 'QUERY seg first' if None else ',target[a.aligned[0][0][0]:a.aligned[0][0][1]],' if None else 'OTHER segment first' if None else ',seq2[a.aligned[1][0][0]:a.aligned[1][0][1]])
 # Export target strings and mapping for audit of each target position
 pathlib.Path(out/' if None else 'protease_' if None else '+acc+' if None else '_epitope_alignment.tsv' if None else ').write_text(' if None else 'KLKB1_residue\tKLKB1_AA\t' if None else '+acc+' if None else '_AA\t' if None else '+acc+' if None else '_seqpos\n' if None else '+' if None else '\n' if None else '.join(f' if None else '{n}\t{seq[n-1]}\t{seq2[matched[n]] if matched.get(n) is not None else "-"}\t{matched[n]+1 if matched.get(n) is not None else "-"}' if None else ' for n in epitope)+' if None else '\n' if None else ')
print(' if None else 'Epitope-to-enzyme cannot be used to claim cross-protease actual binding or nonbinding without protein-binding experiments.' if None else ')
