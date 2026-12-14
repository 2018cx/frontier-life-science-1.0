import gzip, warnings, urllib.request, time, os
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from Bio.PDB import PDBParser, Selection, Superimposer
from Bio.Align import PairwiseAligner
p=PDBParser(QUIET=True)
three2one={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
def load(f): return p.get_structure('x', gzip.open(f,'rt'))[0]
def seq_of(ch): return ''.join(three2one[r.get_resname()] for r in ch if r.id[0]==' ' and r.get_resname() in three2one)
def res_of(ch): return [r for r in ch if r.id[0]==' ' and r.get_resname() in three2one]
def unp(acc):
    cache=f'/app/data/raw/{acc}.fasta'
    if os.path.exists(cache): return ''.join(open(cache).read().split('\n')[1:])
    for i in range(6):
        try: txt=urllib.request.urlopen(f'https://rest.uniprot.org/uniprotkb/{acc}.fasta',timeout=40).read().decode(); break
        except Exception: time.sleep(3)
    open(cache,'w').write(txt); return ''.join(txt.split('\n')[1:])
def map_unp(chain, acc):
    seq=seq_of(chain); ref=unp(acc); rn=[r.id[1] for r in res_of(chain)]
    al=PairwiseAligner(); al.mode='global'; al.match_score=2; al.mismatch_score=-1; al.open_gap_score=-2; al.extend_gap_score=-0.5
    a,b=al.align(seq,ref)[0][:2]
    mp={}; ai=bi=0
    for x,y in zip(a,b):
        if x!='-': ai+=1
        if y!='-': bi+=1
        if x!='-' and y!='-': mp[rn[ai-1]]=bi
    return mp

s6=load('/app/data/raw/6UMG.pdb.gz'); s7=load('/app/data/raw/7KNU.pdb.gz')
# maps
m6C=map_unp(s6['C'],'Q16602'); m6R=map_unp(s6['R'],'O60894')
m7R=map_unp(s7['R'],'Q16602'); m7E=map_unp(s7['E'],'O60894')
# common UNP CA positions for superposition (ECD only: CALCRL <=133, RAMP1 <=117)
def ca_atoms(model, chain, mp, unp_lo, unp_hi, key):
    out=[]
    for r in res_of(model[chain]):
        u=mp.get(r.id[1])
        if u and unp_lo<=u<=unp_hi and 'CA' in r:
            out.append((key,u,r['CA']))
    return out
a6=ca_atoms(s6,'C',m6C,23,133,'C')+ca_atoms(s6,'R',m6R,26,117,'R')
a7=ca_atoms(s7,'R',m7R,23,133,'C')+ca_atoms(s7,'E',m7E,26,117,'R')
idx6={(k,u):at for k,u,at in a6}; idx7={(k,u):at for k,u,at in a7}
common=sorted(set(idx6)&set(idx7))
ref_at=[idx6[k] for k in common]; mov_at=[idx7[k] for k in common]
sup=Superimposer(); sup.set_atoms(ref_at, mov_at)
print(f'superposition on {len(common)} ECD CA atoms | RMSD = {sup.rms:.2f} A')
rot,tran=sup.rotran
# transform whole 7KNU peptide chain P
for a in Selection.unfold_entities(s7['P'],'A'):
    a.transform(rot,tran)
# also need transformed receptor coords for footprint: transform 7KNU chains R,E too
for ch in ['R','E']:
    for a in Selection.unfold_entities(s7[ch],'A'): a.transform(rot,tran)
# CGRP footprint on receptor (within 5A, using transformed 7KNU receptor + peptide)
pep_at=[a for a in Selection.unfold_entities(s7['P'],'A') if a.element!='H']
footprint={}  # (chain, unp_pos) -> min dist
for ch,mp in [('R',m7R),('E',m7E)]:
    key='C' if ch=='R' else 'R'
    for r in res_of(s7[ch]):
        u=mp.get(r.id[1])
        if not u: continue
        ds=[abs(a-b) for a in r if a.element!='H' for b in pep_at]
        md=min(ds) if ds else 99
        if md<=5.0: footprint[(key,u)]=md
print('\nCGRP peptide footprint residues (<=5A):', len(footprint))
# erenumab epitope from copy 1
ep_df=pd.read_csv('/app/analysis/struct/copy_HLCR_contacts.csv')
ep=set(map(tuple, ep_df[ep_df.side=='epitope'][['chain','unp_res']].dropna().values))
ep={(c,int(u)) for c,u in ep}
fp=set(footprint)
overlap=sorted(ep&fp, key=lambda x:(x[0],x[1]))
print('erenumab epitope residues:', len(ep), '| CGRP footprint:', len(fp), '| overlap:', len(overlap))
print('overlap (UNP):', overlap)
# steric clash: transformed peptide vs 6UMG Fab atoms
fab_at=[a for ch in ('H','L') for a in Selection.unfold_entities(s6[ch],'A') if a.element!='H']
dmin=[]
for b in pep_at:
    dmin.append(min(abs(b-a) for a in fab_at))
dmin=np.array(dmin)
print('\nFab<->transformed CGRP peptide distances:')
print('  min over all peptide atoms: %.2f A'%dmin.min())
print('  peptide atoms <2.0A (severe clash):', int((dmin<2.0).sum()), '| <3.0A:', int((dmin<3.0).sum()), '| <4.0A:', int((dmin<4.0).sum()), 'of', len(dmin))
# peptide vs receptor-only baseline sanity (should be bound, ~2-4A)
rec_at=[a for ch in ('C','R') for a in Selection.unfold_entities(s6[ch],'A') if a.element!='H']
drec=np.array([min(abs(b-a) for a in rec_at) for b in pep_at])
print('  peptide->receptor min distances: median %.2f A'%np.median(drec))
pd.DataFrame([{'chain':c,'unp_res':u,'peptide_min_dist':round(d,2),'in_erenumab_epitope':(c,u) in ep} for (c,u),d in sorted(footprint.items())]).to_csv('/app/analysis/struct/cgrp_footprint.csv',index=False)
import json; json.dump({'rmsd':sup.rms,'n_align':len(common),'n_footprint':len(fp),'n_epitope':len(ep),
                       'n_overlap':len(overlap),'peptide_min_to_fab':float(dmin.min()),
                       'clash_lt2':int((dmin<2).sum()),'clash_lt3':int((dmin<3).sum())},
                      open('/app/analysis/struct/ligand_overlap.json','w'),indent=1)
