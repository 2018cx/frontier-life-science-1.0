import pandas as pd
def parse(path):
    atoms=[]
    for ln in open(path):
        if ln.startswith('ATOM'):
            atoms.append(dict(rec=ln[:6].strip(), serial=ln[6:11], name=ln[12:16], alt=ln[16],
                res=ln[17:20].strip(), chain=ln[21], seq=ln[22:26].strip(),
                x=float(ln[30:38]), y=float(ln[38:46]), z=float(ln[46:54]), occ=ln[54:60], el=ln[76:78].strip()))
    return pd.DataFrame(atoms)
df = parse('/app/data/raw/pdb/5HL1.pdb')
with open('/app/analysis/link2/receptors/5HL1_ABCD_prot.pdb','w') as fh:
    for _,r in df.iterrows():
        fh.write(f"{r['rec']:<6}{int(r['serial']):>5} {r['name']:<4}{r['alt']}{r['res']:>3} {r['chain']}{int(r['seq']):>4}    {r['x']:>8.3f}{r['y']:>8.3f}{r['z']:>8.3f}{r['occ']:>6}          {r['el']:>2}\n")
    fh.write('END\n')
print('atoms', len(df), 'chains', sorted(df.chain.unique()))
