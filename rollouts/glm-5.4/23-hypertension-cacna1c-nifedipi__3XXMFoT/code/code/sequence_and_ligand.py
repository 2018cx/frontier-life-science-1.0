"""(1) Nifedipine built from its systematic name with RDKit; (2) paralog identity of Cav alpha1 subunits;
(3) search of UniProt-derived binding-site table for DHP ligands on Cav sequences."""
import json, numpy as np, pandas as pd, re
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors, inchi
from Bio.Align import PairwiseAligner, substitution_matrices
LOG=open('/app/analysis/logs/sequence_ligand_summary.txt','w')
def P(*a):
    s=' '.join(str(x) for x in a); print(s); LOG.write(s+'\n')
# 1. nifedipine: dimethyl 2,6-dimethyl-4-(2-nitrophenyl)-1,4-dihydropyridine-3,5-dicarboxylate
smi='COC(=O)C1=C(C)NC(C)=C(C(=O)OC)C1c1ccccc1[N+](=O)[O-]'
m=Chem.MolFromSmiles(smi); assert m is not None
m=Chem.AddHs(m)
P('nifedipine (built from systematic name): formula',rdMolDescriptors.CalcMolFormula(m),'MW %.2f'%Descriptors.MolWt(m),
  'HAC',m.GetNumHeavyAtoms(),'rotatable',Descriptors.NumRotatableBonds(m),'TPSA %.1f'%Descriptors.TPSA(m),
  'logP %.2f'%Descriptors.MolLogP(m))
P('InChIKey',inchi.MolToInchiKey(m)); P('canonical SMILES',Chem.MolToSmiles(Chem.RemoveHs(m)))
P('no stereocentres (flagged atoms):',Chem.FindMolChiralCenters(Chem.RemoveHs(m),includeUnassigned=True))
Chem.MolToMolFile(Chem.RemoveHs(m),'/app/analysis/tables/nifedipine_2d.mol')
# 2. paralog identity
seqs=json.load(open('/app/analysis/tables/cav_family_sequences.json'))
al=PairwiseAligner(); al.substitution_matrix=substitution_matrices.load('BLOSUM62'); al.open_gap_score=-11; al.extend_gap_score=-1; al.mode='global'
names=list(seqs); ids=pd.DataFrame(index=names,columns=names,dtype=float)
for a in names:
    for b in names:
        if a==b: ids.loc[a,b]=100.0; continue
        s1,s2=seqs[a]['protein'],seqs[b]['protein']
        sc=al.align(s1,s2)[0]
        n_id=0
        for (qs,qe),(ts,te) in zip(sc.aligned[0],sc.aligned[1]):
            n_id+=sum(x==y for x,y in zip(s1[qs:qe],s2[ts:te]))
        ids.loc[a,b]=100*n_id/min(len(s1),len(s2))
ids.round(1).to_csv('/app/analysis/tables/cav_paralog_identity_percent.csv')
P('\nPairwise sequence identity (% of identical residues over the shorter protein, BLOSUM62 global alignment):'); P(ids.round(1).to_string())
# transmembrane/pore landmarks: S6-like and selectivity filter motifs in each of the 4 repeats (pattern: 4 residues ending in acidic residue + 2 hydrophobic)
p=seqs['CACNA1C']['protein']
filt=[(m.start()+1,m.group()) for m in re.finditer(r'[LIVMFY](?:[TSNAG]|DE)[WY][ACGSTVIL]',p)]
P('\nCACNA1C candidate pore-filter-like motifs (pos, motif):',filt)
# 3. UniProt-derived binding-site table search
import pyarrow.parquet as pq, glob
d=pd.concat([pq.read_table(f).to_pandas() for f in glob.glob('/app/data/raw/uniprot_bs/*.parquet')])
P('\nbinding-site table rows',len(d))
hits=[]
for gn in ['CACNA1C','CACNA1D','CACNA1S']:
    s=seqs[gn]['protein']
    sub=d[d.sequence.apply(lambda x: isinstance(x,str) and x in s)]
    for r in sub.itertuples():
        hits.append(dict(gene=gn,start=int(r.start_binding_site),end=int(r.end_binding_site),site=s[r.start_binding_site-1:r.end_binding_site],SMILES=r.SMILES))
h=pd.DataFrame(hits)
if len(h):
    h['InChIKey']=[inchi.MolToInchiKey(Chem.MolFromSmiles(x)) if Chem.MolFromSmiles(x) else None for x in h.SMILES]
    h['is_nifedipine']=h.InChIKey==inchi.MolToInchiKey(m)
    h.to_csv('/app/analysis/tables/uniprot_binding_sites_cav.csv',index=False)
    P('\nUniProt binding-site annotations found on Cav1.2/1.3/1.1 sequences:'); P(h.to_string(index=False))
    # conservation of annotated site residues across paralogs
    for gn in ['CACNA1D','CACNA1S','CACNA1A','CACNA1B','CACNA1G','CACNA1H']:
        pass
    for r in h[h.gene=='CACNA1C'].itertuples():
        cons={}
        for gn in names:
            s2=seqs[gn]['protein']
            if gn=='CACNA1C': continue
            sc=al.align(p,s2)[0]
            # map CACNA1C positions to gn positions
            mp={}
            for (qs,qe),(ts,te) in zip(sc.aligned[0],sc.aligned[1]):
                for i,j in zip(range(qs,qe),range(ts,te)): mp[i+1]=j+1
            res={pos:(s2[mp[pos]-1] if pos in mp else '-') for pos in range(r.start,r.end+1)}
            cons[gn]=res
        P(f'\nSite {r.start}-{r.end} ({r.site}) ligand={r.SMILES}: residues in other Cav subunits')
        for gn,res in cons.items(): P(f'  {gn}: '+''.join(res[pos] for pos in sorted(res)))
else:
    P('No UniProt binding-site rows map onto Cav sequences')
