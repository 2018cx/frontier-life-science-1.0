import numpy as np
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB.PDBParser import PDBParser
from Bio.PDB import PDBIO, Select, Superimposer
from Bio.PDB.Polypeptide import protein_letters_3to1 as three2one
from Bio import Align
mm=MMCIFParser(QUIET=True); pp=PDBParser(QUIET=True)

def load_cif(f): return mm.get_structure(f, f'data/struct/{f}.cif')[0]
def prot_chain(model, chain='A'):
    return [r for r in model[chain] if r.id[0]==' ' and 'CA' in r]

ref=load_cif('6NZP'); ref_res=[r for r in ref['A'] if r.id[0]==' ' and 'CA' in r]
ref_seq=''.join(three2one[r.resname] for r in ref_res)
lb7=[a for r in ref['A'] if r.resname=='LB7' for a in r if a.element!='H']
lb7_centroid=np.mean([a.coord for a in lb7],axis=0)
print('LB7 centroid (6NZP frame):',lb7_centroid.round(2))

al=Align.PairwiseAligner(); al.mode='global'; al.match_score=2; al.mismatch_score=-1; al.open_gap_score=-4; al.extend_gap_score=-1
def superpose(moving_res, out, sub_range=None):
    if sub_range: moving_res=[r for r in moving_res if sub_range[0]<=r.id[1]<=sub_range[1]]
    mov_seq=''.join(three2one[r.resname] for r in moving_res)
    a=al.align(ref_seq,mov_seq)[0]
    rb,tb=a.aligned
    ref_atoms=[]; mov_atoms=[]
    for (rs,re_),(ts,te) in zip(rb,tb):
        for k in range(re_-rs):
            ref_atoms.append(ref_res[rs+k]['CA']); mov_atoms.append(moving_res[ts+k]['CA'])
    sup=Superimposer(); sup.set_atoms(ref_atoms,mov_atoms); sup.apply(mov_atoms[0].get_parent().get_parent().get_parent())
    print(out,'aligned Cα pairs:',len(ref_atoms),'RMSD:',round(sup.rms,2))
    model=moving_res[0].get_parent().get_parent()
    keep={(r.id[1],r.id[2]) for r in moving_res}
    io=PDBIO(); io.set_structure(model)
    class Keep(Select):
        def accept_residue(self,res): return res.id[0]==' ' and (res.id[1],res.id[2]) in keep
        def accept_atom(self,atom): return atom.element!='H'
    io.save(out,Keep())

superpose(prot_chain(load_cif('4L00')),'work/dock/jak1_jh2.pdb')
superpose(prot_chain(load_cif('4FVQ')),'work/dock/jak2_jh2.pdb')
af=pp.get_structure('AF','data/struct/AF-P52333-JAK3.pdb')[0]
superpose(prot_chain(af),'work/dock/jak3_jh2_af.pdb',sub_range=(521,781))
io=PDBIO(); io.set_structure(ref)
class KeepRef(Select):
    def accept_residue(self,res): return res.parent.id=='A' and res.id[0]==' '
    def accept_atom(self,atom): return atom.element!='H'
io.save('work/dock/tyk2_jh2.pdb',KeepRef())
j1=load_cif('4GVJ')
adp=[a for r in j1['A'] if r.resname=='ADP' for a in r if a.element!='H']
adp_centroid=np.mean([a.coord for a in adp],axis=0)
io=PDBIO(); io.set_structure(j1)
class KeepJ1(Select):
    def accept_residue(self,res): return res.parent.id=='A' and res.id[0]==' '
    def accept_atom(self,atom): return atom.element!='H'
io.save('work/dock/tyk2_jh1.pdb',KeepJ1())
print('ADP centroid (4GVJ frame):',adp_centroid.round(2))
np.save('work/dock/centroids.npy',{'lb7':lb7_centroid,'adp':adp_centroid},allow_pickle=True)
