import json
from pathlib import Path
from Bio import Align
DATA=Path('/app/data');OUT=Path('/app/analysis/outputs')
human=json.load(open(DATA/'P20648.json'))['sequence']['value']
aligner=Align.PairwiseAligner();aligner.mode='global';aligner.match_score=2;aligner.mismatch_score=-1;aligner.open_gap_score=-5;aligner.extend_gap_score=-1
result={'human_accession':'P20648','human_length':len(human),'homologs':{}}
for acc in ['P27112','P19156']:
    u=json.load(open(DATA/f'{acc}.json'));seq=u['sequence']['value'];aln=aligner.align(human,seq)[0]
    identical=0;aligned=0
    for (hi0,hi1),(si0,si1) in zip(*aln.aligned):
        aligned+=hi1-hi0
        identical+=sum(human[i]==seq[j] for i,j in zip(range(hi0,hi1),range(si0,si1)))
    result['homologs'][acc]={'organism':u['organism']['scientificName'],'length':len(seq),'aligned_positions':int(aligned),'identical_positions':int(identical),'identity_percent':float(100*identical/aligned)}
(OUT/'sequence_identity.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2))
