from Bio.PDB import PDBParser
from Bio.Align import PairwiseAligner
import numpy as np, json

def read_fasta(p):
    return ''.join(x.strip() for x in open(p) if not x.startswith('>'))
human=read_fasta('/app/data/P47989.fasta'); bovine=read_fasta('/app/data/P80457.fasta')
a=PairwiseAligner(); a.mode='global'; a.match_score=2; a.mismatch_score=-1; a.open_gap_score=-10; a.extend_gap_score=-0.5
aln=a.align(bovine,human)[0]
# make mapping from bovine 0-based position to human 0-based position
bmap={}
for (bs,be),(hs,he) in zip(*aln.aligned):
    for i,j in zip(range(bs,be),range(hs,he)): bmap[i]=j
ident=sum(bovine[i]==human[j] for i,j in bmap.items())
print(f'Global alignment bovine={len(bovine)} human={len(human)} aligned_pairs={len(bmap)} identical={ident} identity={ident/min(len(bovine),len(human)):.4f}')

parser=PDBParser(QUIET=True)
results={}
for pdb,lig,cocof in [('8J79','141','ZXF'),('3BDJ','141','EAK')]:
    s=parser.get_structure(pdb,f'/app/data/{pdb}.pdb')
    model=next(s.get_models()); chain=model['A']
    ligs=[r for r in chain if r.id[0].strip().endswith('_'+lig)]
    cofs=[r for r in chain if r.id[0].strip().endswith('_'+cocof)]
    if not ligs:
        # ligand may be chain separate
        ligs=[r for c in model for r in c if r.id[0].strip().endswith('_'+lig)]
    print('\n',pdb,'ligands',[(r.get_parent().id,r.id[1],len(list(r.get_atoms()))) for r in ligs], 'cofactors',[(r.id[1],len(list(r.get_atoms()))) for r in cofs])
    out=[]
    for lr in ligs:
      atoms=[x for x in lr.get_atoms() if x.element!='H']
      # ligand-cofactor minimum distances and Mo-ligand O
      cofdist=[]
      for cr in cofs:
       for aa in atoms:
        for ca in cr.get_atoms():
         cofdist.append((float(np.linalg.norm(aa.coord-ca.coord)),aa.name,ca.name,aa.coord.tolist(),ca.coord.tolist()))
      cofdist.sort()
      molig=[]
      for rr in chain:
       if rr.id[0].strip() or rr.id[0].startswith('W'): continue
       md=1e9; pair=None
       for ra in rr.get_atoms():
        for la in atoms:
         d=float(np.linalg.norm(ra.coord-la.coord))
         if d<md: md=d; pair=(ra.name,la.name)
       if md<=4.5: molig.append((rr.id[1],rr.get_resname(),md,pair[0],pair[1]))
      molig.sort(key=lambda x:x[2])
      rec={'ligand_chain':lr.get_parent().id,'ligand_resid':lr.id[1], 'cofactor_min_distances':cofdist[:8], 'protein_contacts_4_5A':molig}
      out.append(rec)
      print(' ligand',lr.get_parent().id,lr.id[1],'nearest cofactor atom distances:')
      for d,aa,ca,_,_ in cofdist[:8]: print(f'  {aa}-{ca} {d:.3f} A')
      print(' protein contacts <=4.5A:')
      for rn,res,d,ra,la in molig:
       bpos=rn-1; hpos=bmap.get(bpos)
       bres=bovine[bpos] if 0<=bpos<len(bovine) else '?'
       hres=human[hpos] if hpos is not None else '?'
       print(f'  bovine {res}{rn} (UniProt {bres}{bpos+1}) {ra}-{la} {d:.3f} A -> human {hres}{hpos+1 if hpos is not None else "NA"} conserved={bres==hres}')
    results[pdb]=out
open('/app/analysis/out/structural_contacts.json','w').write(json.dumps(results,indent=2))
