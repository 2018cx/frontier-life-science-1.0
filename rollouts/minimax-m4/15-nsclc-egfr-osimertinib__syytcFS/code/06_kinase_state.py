"""Kinase conformational state of the EGFR kinase domain in each osimertinib complex.
Residues are located by sequence motif (not by deposited numbering), so the metric is
robust to construct-specific numbering:
  beta3 lysine  = K of the conserved 'VAIK' motif  (Lys745 in UniProt P00533 numbering)
  alphaC Glu    = the Glu 17 residues downstream     (Glu762)
  DFG Asp       = D of the 'DFG' motif               (Asp855)
Metrics: catalytic salt bridge distance (Lys NZ ... Glu OE) and the beta3-Lys / alphaC-Glu
CA-CA distance, which is short when the alphaC helix is in (active) and long when it is out."""
import numpy as np, json, os, requests, net
from Bio.PDB import PDBParser
import warnings; warnings.filterwarnings('ignore')

H={'User-Agent':'curl/8.0'}
ref_ids=['1XKK']
for i in ref_ids:
    p=f'data/pdb/{i}.pdb'
    if not os.path.exists(p):
        r=requests.get(f'https://files.rcsb.org/download/{i}.pdb', headers=H, timeout=120)
        if r.status_code==200: open(p,'w').write(r.text)
parser=PDBParser(QUIET=True)
AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H',
     'ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W',
     'TYR':'Y','VAL':'V'}
def metrics(pid):
    s=parser.get_structure(pid, f'data/pdb/{pid}.pdb'); m=s[0]
    for ch in m:
        res=[r for r in ch if r.id[0]==' ']
        if len(res)<200: continue
        seq=''.join(AA3.get(r.resname.strip(),'X') for r in res)
        i=seq.find('VAIK')
        if i<0: continue
        K=res[i+3]
        Knum=K.id[1]
        Ecand=[r for r in res if r.id[1]==Knum+17]
        if not Ecand: continue
        E=Ecand[0]
        j=seq.find('DFG')
        D=res[j] if j>=0 else None
        def atom(r,name):
            for a in r:
                if a.name==name: return a.coord
            return None
        nz=atom(K,'NZ'); oe=[x for x in (atom(E,'OE1'), atom(E,'OE2')) if x is not None]
        d_salt=min(float(np.linalg.norm(nz-x)) for x in oe) if (nz is not None and oe) else None
        caK=atom(K,'CA'); caE=atom(E,'CA')
        d_ca=float(np.linalg.norm(caK-caE))
        return dict(pdb=pid, chain=ch.id, lys=K.id[1], glu=E.id[1],
                    res790=[r.resname.strip() for r in res if r.id[1]==K.id[1]+45],
                    res858=[r.resname.strip() for r in res if r.id[1]==D.id[1]+3] if D else None,
                    dfg_asp=D.id[1] if D else None,
                    salt_bridge=round(d_salt,2) if d_salt else None, ca_ca=round(d_ca,2))
    return dict(pdb=pid, error='no VAIK motif found')

ids=json.load(open('data/osimertinib_pdb_ids.json'))
rows=[metrics(i) for i in ids]+[metrics(i) for i in ref_ids]
print(f"{'pdb':6s} {'ch':3s} {'Lys':>5s} {'Glu':>5s} {'DFG-D':>6s} {'salt bridge (NZ-OE)':>19s} {'CA-CA':>7s}  note")
for r in rows:
    if 'error' in r: print(r['pdb'], r['error']); continue
    tag='' if r['pdb'] in ids else '  reference (no osimertinib)'
    sb = r['salt_bridge']
    print(f"{r['pdb']:6s} {r['chain']:3s} {r['lys']:5d} {r['glu']:5d} {str(r['dfg_asp']):>6s} "
          f"{(f'{sb:.2f}' if sb is not None else 'n/a'):>19s} {r['ca_ca']:7.2f}{tag}")
json.dump(rows, open('out/kinase_state.json','w'), indent=1)
