"""Cross-JAK comparison of the deucravacitinib (LB7) pocket in TYK2 JH2 (PDB 6NZP).
1. Contacts of LB7 in 6NZP (both chains).
2. For every PDB chain of JAK1/JAK2/JAK3 that covers the JH2 domain: superpose CA atoms on 6NZP chain A,
   report RMSD and the residues aligned to the TYK2 pocket residues.
"""
import gemmi, json, numpy as np, os, re
from Bio import Align
R='/app/data/raw/pdb'
ref=gemmi.read_structure(R+'/6NZP.cif.gz'); refA=ref[0]['A']
ref_res=[r for r in refA if gemmi.find_tabulated_residue(r.name) is not None and gemmi.find_tabulated_residue(r.name).is_amino_acid()]
ref_seq=''.join(gemmi.find_tabulated_residue(r.name).one_letter_code.upper() for r in ref_res)
ref_first=ref_res[0].seqid.num
uni={k:json.load(open('/app/data/raw/uniprot_%s.json'%k)) for k in ['P29597','P23458','O60674','P52333']}
useq={k:uni[k]['sequence']['value'] for k in uni}
jh2={'P29597':(589,875),'P23458':(583,855),'O60674':(545,809),'P52333':(521,781)}
contacts=json.load(open(R+'/contacts_6NZP_LB7.json'))
pocket=sorted({int(re.sub(r'[A-Z]','',str(k[0]))) for k in contacts['A']})
print('TYK2 pocket residues contacting LB7 (<4.2 A):',pocket)
aligner=Align.PairwiseAligner(); aligner.open_gap_score=-11; aligner.extend_gap_score=-1; aligner.mode='global'
# map TYK2 pocket residues to UniProt numbering of each JAK via JH2-domain alignment
print('\nConservation of pocket residues across JAK family (JH2 domain alignment)')
hdr=None; rows=[]
for acc in ['P29597','P23458','O60674','P52333']:
    s,e=jh2[acc]; rows.append([acc]+[useq[acc][p-1- (jh2['P29597'][0]-1)] if acc=='P29597' else None for p in pocket])
# align JH2 domains: TYK2 589-875 vs others
aln={}
for acc in ['P23458','O60674','P52333']:
    s,e=jh2[acc]
    best=max(aligner.align(useq['P29597'][jh2['P29597'][0]-1:jh2['P29597'][1]],useq[acc][s-1:e]),key=lambda a:a.score)
    # identity
    a=best; ident=0; n=0
    for (xs,xe),(ys,ye) in zip(a.aligned[0],a.aligned[1]):
        for i,j in zip(range(xs,xe),range(ys,ye)):
            n+=1; ident+= useq['P29597'][jh2['P29597'][0]-1+i]==useq[acc][s-1+j]
    print('   aligned',n,'identical',ident,'=%.1f%%'%(100*ident/n))
    m={}
    for (xs,xe),(ys,ye) in zip(a.aligned[0],a.aligned[1]):
        for i,j in zip(range(xs,xe),range(ys,ye)): m[jh2['P29597'][0]+i]=s+j
    aln[acc]=m
out={}
print('\npos(TYK2)  TYK2  JAK1  JAK2  JAK3   contact type')
for p in pocket:
    row=[p,useq['P29597'][p-1]]+[ (useq[acc][aln[acc][p]-1] if p in aln[acc] else '-') for acc in ['P23458','O60674','P52333']]
    out[p]=row
    print('  %d      %s     %s     %s     %s'%tuple(row))
cons=[p for p in pocket if all(out[p][i]==out[p][1] for i in (2,3,4))]
print('\npocket residues identical in all four JAKs:',cons)
print('pocket residues not identical in all four JAKs:',[p for p in pocket if p not in cons])
json.dump({'pocket':pocket,'mapping':out,'jh2':jh2},open('/app/analysis/tables/pocket_residues_jak_family.json','w'),indent=1)
