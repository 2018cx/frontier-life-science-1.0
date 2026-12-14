import pandas as pd, os

def parse(path):
    atoms=[]
    for ln in open(path):
        if ln.startswith(('ATOM','HETATM')):
            atoms.append(dict(rec=ln[:6].strip(), serial=int(ln[6:11]), name=ln[12:16], alt=ln[16],
                res=ln[17:20].strip(), chain=ln[21], seq=int(ln[22:26]),
                x=float(ln[30:38]), y=float(ln[38:46]), z=float(ln[46:54]),
                occ=float(ln[54:60] or 1.0), b=float(ln[60:66] or 0.0),
                el=(ln[76:78].strip() or ln[12:16].strip()[0])))
    return pd.DataFrame(atoms)

def write_pdb(df, path):
    with open(path,'w') as fh:
        for i,(_,r) in enumerate(df.iterrows(),1):
            name = r['name'] if len(r['name'])==4 else ' '+r['name'][:3]
            fh.write(f"ATOM  {i:>5} {name:<4}{r['alt']}{r['res']:>3} {r['chain']}{r['seq']:>4}    "
                     f"{r['x']:>8.3f}{r['y']:>8.3f}{r['z']:>8.3f}{r['occ']:>6.2f}{r['b']:>6.2f}          {r['el']:>2}\n")
        fh.write('END\n')

jobs = [
 ('/app/data/raw/pdb/5HL1.pdb', None, '/app/analysis/link2/receptors/5HL1_ABCD_prot.pdb'),
 ('/app/data/raw/pdb/3VOZ.pdb', ['A'], '/app/analysis/link2/receptors/3VOZ_A_prot.pdb'),
 ('/app/data/raw/pdb/4O7D.pdb', ['A'], '/app/analysis/link2/receptors/4O7D_A_prot.pdb'),
 ('/app/data/raw/pdb/3VOY.pdb', ['A'], '/app/analysis/link2/receptors/3VOY_A_prot.pdb')]
for src, chains, out in jobs:
    df = parse(src)
    df = df[df['rec']=='ATOM']
    if chains: df = df[df['chain'].isin(chains)]
    write_pdb(df, out)
    print(out, len(df), 'atoms; blank elements:', (df['el']=='').sum())
