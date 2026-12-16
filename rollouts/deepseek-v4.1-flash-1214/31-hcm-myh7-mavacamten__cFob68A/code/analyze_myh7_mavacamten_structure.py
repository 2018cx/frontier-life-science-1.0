import gzip,tempfile,os,math,sys,json
import numpy as np
from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import protein_letters_3to1
from rdkit import Chem
from rdkit.Chem import inchi

# Verify exact molecular identity from PubChem and RCSB component dictionaries.
def ik(path):
    m=Chem.MolFromMolFile(path,removeHs=False)
    return inchi.MolToInchiKey(m), Chem.MolToSmiles(Chem.RemoveHs(m))
pc=ik('/app/data/raw/pubchem_mavacamten_3d.sdf')
rs=ik('/app/data/raw/ligand_XB2_ideal.sdf')
print('identity PubChem_3D',pc,'RCSB_XB2',rs,'exact_key_match',pc[0]==rs[0])
uniprot=json.load(open('/app/data/raw/uniprot_P12883.json'))
useq=uniprot['sequence']['value']
aa3to1={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G',
        'HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S',
        'THR':'T','TRP':'W','TYR':'Y','VAL':'V'}

def load(pdbid):
    gz=f'/app/data/raw/{pdbid}.cif.gz'
    txt=gzip.open(gz,'rt').read()
    f=tempfile.NamedTemporaryFile(mode='w',suffix='.cif',delete=False);f.write(txt);f.close()
    try:return MMCIFParser(QUIET=True).get_structure(pdbid,f.name)
    finally:os.unlink(f.name)

def contacts(pdbid,cut=4.5):
    s=load(pdbid); model=next(s.get_models()); ligs=[]; prots=[]
    for chain in model:
      for res in chain:
        h=res.id[0]
        if h.endswith('XB2'):
          ligs.append((chain.id,res))
        elif h==' ' and res.resname!='HOH':
          prots.append((chain.id,res))
    print('\n',pdbid,'chains',[(c.id,sum(1 for _ in c)) for c in model],'XB2 copies',[(c,r.id[1]) for c,r in ligs])
    all_contact_sets=[]
    for lc,l in ligs:
      la=np.array([a.coord for a in l.get_atoms() if a.element!='H'])
      found=[]
      for ch,res in prots:
        if ch!=lc: continue
        ra=np.array([a.coord for a in res.get_atoms() if a.element!='H'])
        if len(ra)==0:continue
        d=np.linalg.norm(la[:,None,:]-ra[None,:,:],axis=2)
        md=float(d.min())
        if md<=cut:found.append((res.id[1],res.resname,md,min([a.name for a in res.get_atoms()]),min([a.name for a in l.get_atoms()])))
      found.sort(key=lambda x:x[2])
      all_contact_sets.append({(x[0],x[1]) for x in found})
      print('contacts <=',cut,'chain',lc,'count',len(found))
      for x in found:print(f' {x[2]:.2f} A {x[1]}{x[0]}')
      # neighbors to bound nucleotide / Mg
      for target in ['ADP','BEF','VO4','PO4','MG']:
        for r2 in ([r for r in model[lc] if r.resname==target] if lc in model else []):
          ta=np.array([a.coord for a in r2.get_atoms() if a.element!='H'])
          if len(ta): print('nearest ligand to',target,r2.id[1],float(np.linalg.norm(la[:,None,:]-ta[None,:,:],axis=2).min()))
      mismatch=[(x[0],x[1]) for x in found if x[0]<=len(useq) and aa3to1.get(x[1])!=useq[x[0]-1]]
      print('sequence-numbering mismatches',mismatch)
    if len(all_contact_sets)>1:
      common=sorted(set.intersection(*all_contact_sets))
      print('common contacts <=',cut,'all chains',len(common),[(n,rn) for n,rn in common])
    return s

contacts('8QYR',5.0)
contacts('9GZ2',5.0)
contacts('8QYQ',5.0)
