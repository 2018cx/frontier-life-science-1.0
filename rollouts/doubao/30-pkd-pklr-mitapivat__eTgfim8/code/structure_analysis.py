import warnings, json, os
warnings.filterwarnings('ignore')
import numpy as np
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB import Superimposer
from Bio import Align
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign, Descriptors

DATA='/app/data'; RES='/app/proof/results'; os.makedirs(RES,exist_ok=True)
parser=MMCIFParser(QUIET=True)
out={}

def fasta_seq(path):
    return ''.join(l.strip() for l in open(path) if not l.startswith('>'))
R_seq=fasta_seq(f'{DATA}/P30613-1.fasta')
L_seq=fasta_seq(f'{DATA}/P30613-2.fasta')
AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I',
'LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}

def entity_seq(pid):
    d=MMCIF2Dict(f'{DATA}/pdb/{pid}.cif')
    return ''.join(AA3[m] for m in d['_entity_poly_seq.mon_id'] if m in AA3)

def load(pid):
    return parser.get_structure(pid, f'{DATA}/pdb/{pid}.cif')

aligner=Align.PairwiseAligner(); aligner.mode='global'
aligner.match_score=2; aligner.mismatch_score=-1; aligner.open_gap_score=-2; aligner.extend_gap_score=-0.5
def align_map(s1,s2):
    al=aligner.align(s1,s2)[0]; m={}
    for (a0,a1),(b0,b1) in zip(al.aligned[0],al.aligned[1]):
        for k in range(a1-a0): m[a0+k]=b0+k
    return m

# ---------------- Part 1: identity validation ----------------
seqval={}
for pid,ref in [('9WDO',R_seq),('9WDQ',R_seq),('9WDR',R_seq),('9WDT',R_seq),('9VXP',R_seq),
                ('9WEZ',R_seq),('9W81',R_seq),('8XFD',L_seq),('14CK',L_seq)]:
    es=entity_seq(pid)
    m=align_map(es,ref)
    ident=sum(es[a]==ref[b] for a,b in m.items())/len(m)
    model=next(load(pid).get_models())
    obs=sorted({r.id[1] for c in model for r in c if r.id[0]==' '})
    seqval[pid]={'entity_len':len(es),'ref_len':len(ref),'aligned':len(m),'identity':round(ident,5),
                 'observed_residue_minmax':[obs[0],obs[-1]],'n_observed_residues':len(obs)}
out['sequence_validation']=seqval

wv2_smi=open(f'{DATA}/wv2_smiles.txt').read().strip()
pc_smi=open(f'{DATA}/pubchem_smiles.txt').read().strip()
m_wv2=Chem.MolFromSmiles(wv2_smi); m_pc=Chem.MolFromSmiles(pc_smi)
ident={'rdkit_inchikey_WV2':Chem.MolToInchiKey(m_wv2),'rdkit_inchikey_pubchem':Chem.MolToInchiKey(m_pc),
       'inchikey_match':Chem.MolToInchiKey(m_wv2)==Chem.MolToInchiKey(m_pc),
       'formula_WV2':Descriptors.rdMolDescriptors.CalcMolFormula(m_wv2),
       'formula_pubchem':Descriptors.rdMolDescriptors.CalcMolFormula(m_pc),
       'heavy_atoms':m_wv2.GetNumHeavyAtoms()}
# 3D geometry: WV2 experimental coords vs PubChem 3D conformer
s=load('9WDO'); model=next(s.get_models())
ligs=[r for c in model for r in c if r.get_resname()=='WV2']
r0=sorted(ligs,key=lambda r:r.parent.id)[0]
atoms=[a for a in r0 if a.element!='H']
from rdkit.Geometry import Point3D
rw=Chem.RWMol()
for a in atoms: rw.AddAtom(Chem.Atom(a.element))
conf=Chem.Conformer(len(atoms))
for i,a in enumerate(atoms): conf.SetAtomPosition(i, Point3D(float(a.coord[0]),float(a.coord[1]),float(a.coord[2])))
rw.AddConformer(conf); xyz_mol=rw.GetMol()
try:
    wv2_3d=AllChem.AssignBondOrdersFromTemplate(Chem.RemoveHs(m_wv2), xyz_mol)
    pc3d=Chem.MolFromMolFile(f'{DATA}/mitapivat_3d.sdf', removeHs=True)
    pc3d_t=AllChem.AssignBondOrdersFromTemplate(Chem.RemoveHs(m_pc), pc3d)
    rms=rdMolAlign.AlignMol(pc3d_t, wv2_3d)
    ident['heavy_atom_RMSD_pubchem3D_vs_9WDO_exp']=round(float(rms),3)
except Exception as e:
    ident['rmsd_error']=str(e)[:150]
out['ligand_identity']=ident

# ---------------- Part 2: contact analysis ----------------
POLAR={'N','O'}; POS={'LYS','ARG'}; NEG={'ASP','GLU'}
def heavy(res): return [a for a in res if a.element!='H']
def center(res): return np.mean([a.coord for a in heavy(res)],axis=0)
def contacts(pid, lname, cutoff=4.5):
    model=next(load(pid).get_models())
    ligs=sorted([r for c in model for r in c if r.get_resname()==lname], key=lambda r:(r.parent.id,r.id[1]))
    prot=[(c.id,r) for c in model for r in c if r.id[0]==' ']
    per_copy=[]
    for lig in ligs:
        la=heavy(lig); rows=[]
        for cid,r in prot:
            ds=[(np.linalg.norm(a.coord-b.coord),a,b) for a in la for b in heavy(r)]
            dmin=min(d for d,_,_ in ds)
            if dmin<=cutoff:
                polar=[d for d,a,b in ds if d<=3.5 and a.element in POLAR and b.element in POLAR]
                hyd=[d for d,a,b in ds if d<=4.0 and a.element=='C' and b.element=='C']
                salt=[d for d,a,b in ds if d<=4.0 and ((a.element in('N','O')) and (b.element in('N','O')))
                      and ((r.get_resname() in POS|NEG))]
                rows.append({'chain':cid,'resnum':r.id[1],'res':r.get_resname(),'min_dist':round(float(dmin),2),
                             'polar_contacts_le3.5':len(polar),'hydrophobic_le4.0':len(hyd),
                             'charged_polar_le4.0':len(salt)})
        per_copy.append({'lig_chain':lig.parent.id,'n_contact_residues':len(rows),
                         'own_chain_contacts':sum(1 for x in rows if x['chain']==lig.parent.id),
                         'other_chain_contacts':sum(1 for x in rows if x['chain']!=lig.parent.id),
                         'residues':sorted(rows,key=lambda x:x['min_dist'])})
    return per_copy

contact_summary={}
for pid in ['9WDO','8XFD','14CK']:
    cc=contacts(pid,'WV2')
    contact_summary[pid]=cc
out['mitapivat_contacts']=contact_summary

# pocket residue set (R-type numbering) from 9WDO, union across 4 copies
pocket_R=sorted({x['resnum'] for cp in contact_summary['9WDO'] for x in cp['residues']})
pocket_L=sorted({x['resnum'] for cp in contact_summary['8XFD'] for x in cp['residues']} |
                {x['resnum'] for cp in contact_summary['14CK'] for x in cp['residues']})
RL=align_map(R_seq,L_seq); L2R={v:k for k,v in RL.items()}
pocket_L_mapped_to_R=sorted({L2R[p-1]+1 for p in pocket_L if (p-1) in L2R})
out['pocket_comparison']={'Rtype_pocket_residues_9WDO':pocket_R,
                          'Ltype_pocket_residues_8XFD_14CK':pocket_L,
                          'Ltype_mapped_to_R_numbering':pocket_L_mapped_to_R,
                          'intersection':sorted(set(pocket_R)&set(pocket_L_mapped_to_R)),
                          'R_only':sorted(set(pocket_R)-set(pocket_L_mapped_to_R)),
                          'L_only':sorted(set(pocket_L_mapped_to_R)-set(pocket_R))}

# ---------------- Part 3: pocket location & overlap ----------------
def ligand_centers(pid,lname):
    model=next(load(pid).get_models())
    return {r.parent.id:center(r) for c in model for r in c if r.get_resname()==lname}
# R-type constructs share numbering -> align chain A CA then measure ligand center distances
def ca_map(pid,chain_id='A'):
    model=next(load(pid).get_models())
    ch=model[chain_id]
    return {r.id[1]:r['CA'].coord for r in ch if r.id[0]==' ' and 'CA' in r}
base_pid='9WDO'; base_ca=ca_map(base_pid)
def transform_to(pid):
    ca=ca_map(pid); common=sorted(set(base_ca)&set(ca))
    ref=np.array([base_ca[n] for n in common]); mov=np.array([ca[n] for n in common])
    sup.set_atoms([type('X',(),{'coord':c})() for c in ref],[type('X',(),{'coord':c})() for c in mov])
    return sup, common
from Bio.PDB.Atom import Atom
def sup_to_base(pid):
    ca=ca_map(pid); common=sorted(set(base_ca)&set(ca))
    ref=[Atom(('CA',),base_ca[n],0,1,' ','CA',n,'C') for n in common]
    mov=[Atom(('CA',),ca[n],0,1,' ','CA',n,'C') for n in common]
    sup=Superimposer(); sup.set_atoms(ref,mov)
    return sup, common
overlap={}
for pid,lname in [('9WEZ','AFP'),('9W81','A1EVM'),('9VXP',None)]:
    sup,common=sup_to_base(pid)
    if lname is None: continue
    ctrs=ligand_centers(pid,lname)
    base_ctrs=ligand_centers('9WDO','WV2')
    # transform each ligand center
    Rm,t=sup.rotran
    mapped={k:Rm@v+t for k,v in ctrs.items()}
    # nearest WV2 center distance
    pairs=[]
    for k,v in mapped.items():
        d=min((np.linalg.norm(v-w),bk) for bk,w in base_ctrs.items())
        pairs.append((k,round(float(d[0]),2),d[1]))
    overlap[pid]={'n_ligands':len(ctrs),'nearest_WV2_center_distance_A':pairs,
                  'alignment_residues':len(common)}
# 8XFD internal: WV2 vs FBP vs oxalate (active-site analog) within one coordinate frame
model=next(load('8XFD').get_models())
wv2=[r for c in model for r in c if r.get_resname()=='WV2']
fbp=[r for c in model for r in c if r.get_resname()=='FBP']
oxl=[r for c in model for r in c if r.get_resname()=='OXL']
def nearest_between(A,B):
    best=(1e9,None,None)
    for a in A:
        for b in B:
            d=np.linalg.norm(center(a)-center(b))
            if d<best[0]: best=(float(d), (a.parent.id,a.id[1]),(b.parent.id,b.id[1]))
    return round(best[0],2),best[1],best[2]
overlap['8XFD_internal']={'WV2_FBP_center_distance':nearest_between(wv2,fbp),
                          'WV2_oxalate_center_distance':nearest_between(wv2,oxl),
                          'n_WV2':len(wv2),'n_FBP':len(fbp),'n_oxalate':len(oxl)}
# 9WDO: WV2 distance to catalytic residues 313/339 and FBP-pocket residues 475-480/559-564
model=next(load('9WDO').get_models())
resdict={(c.id,r.id[1]):r for c in model for r in c if r.id[0]==' '}
wd={}
for ch in sorted({r.parent.id for r in ligs}):
    lig=[r for r in ligs if r.parent.id==ch][0]
    lc=center(lig)
    wd[ch]={}
    for label,pos in [('catalytic_D313',313),('catalytic_D339',339),('FBP_pocket_R479',479),
                      ('FBP_pocket_R559',559),('FBP_pocket_W558',558),('active_site_K250',250)]:
        if (ch,pos) in resdict:
            wd[ch][label]=round(float(np.linalg.norm(lc-center(resdict[(ch,pos)]))),2)
overlap['9WDO_WV2_to_functional_sites']=wd
out['pocket_overlap']=overlap

# ---------------- Part 4: conformational comparison ----------------
domains={'N_term':range(66,85),'A_domain':list(range(85,161))+list(range(263,434)),
         'B_domain':range(161,263),'C_domain':range(434,575)}
def ca_coords(pid):
    model=next(load(pid).get_models()); ch=model['A']
    return {r.id[1]:r['CA'].coord for r in ch if r.id[0]==' ' and 'CA' in r}
pids=['9VXP','9WDO','9WEZ','9W81']
conf={}
for p1,p2 in [('9VXP','9WDO'),('9VXP','9WEZ'),('9WDO','9WEZ'),('9WDO','9W81'),('9WEZ','9W81'),('9VXP','9W81')]:
    c1,c2=ca_coords(p1),ca_coords(p2); common=sorted(set(c1)&set(c2))
    row={'common_CA':len(common)}
    for dname,pos in domains.items():
        idx=[n for n in common if n in pos]
        if len(idx)<20: continue
        ref=np.array([c1[n] for n in idx]); mov=np.array([c2[n] for n in idx])
        # Kabsch
        rc,mc=ref.mean(0),mov.mean(0); r0,m0=ref-rc,mov-mc
        H=m0.T@r0; U,S,Vt=np.linalg.svd(H); Rm=Vt.T@U.T
        rmsd=np.sqrt(((m0@Rm.T-r0)**2).sum(1).mean())
        row[dname+'_CA_RMSD']=round(float(rmsd),3)
    # whole
    ref=np.array([c1[n] for n in common]); mov=np.array([c2[n] for n in common])
    rc,mc=ref.mean(0),mov.mean(0); r0,m0=ref-rc,mov-mc
    H=m0.T@r0; U,S,Vt=np.linalg.svd(H); Rm=Vt.T@U.T
    row['whole_chain_CA_RMSD']=round(float(np.sqrt(((m0@Rm.T-r0)**2).sum(1).mean())),3)
    conf[f'{p1}_vs_{p2}']=row
out['conformation_RMSD']=conf

def _conv(o):
    if isinstance(o,np.integer): return int(o)
    if isinstance(o,np.floating): return float(o)
    return str(o)
json.dump(out, open(f'{RES}/structure_results.json','w'), indent=1, default=_conv)
print(json.dumps(out, indent=1, default=_conv)[:8000])
