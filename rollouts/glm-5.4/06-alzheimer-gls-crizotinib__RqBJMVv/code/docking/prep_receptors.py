import subprocess, urllib.request, gzip, os, numpy as np, glob
os.environ['PATH']=os.path.expanduser('~/.local/bin')+':'+os.environ['PATH']
os.makedirs('rec',exist_ok=True)
res={}
for pdb in ['2XP2','2WGJ']:
    fn=f'rec/{pdb}.pdb'
    if not os.path.exists(fn):
        open(fn,'wb').write(urllib.request.urlopen(f'https://files.rcsb.org/download/{pdb}.pdb',timeout=60).read())
    lines=open(fn).readlines()
    # first chain only
    ch=sorted({l[21] for l in lines if l.startswith('ATOM')})[0]
    prot=[l for l in lines if l.startswith('ATOM') and l[21]==ch]
    het={}
    for l in lines:
        if l.startswith('HETATM') and l[21]==ch:
            nm=l[17:20].strip()
            if nm not in ('HOH','GOL','EDO','PEG','SO4','PO4','ACT','CL','NA','MG','MN','DMS','TRS','MES','BME','PEG','PGE','1PE','IMD','NH4','FPO','BR'): het.setdefault(nm,[]).append(l)
    if not het: print(pdb,'no ligand'); continue
    lig=max(het,key=lambda k:len(het[k]))
    xyz=np.array([list(map(float,l[30:54].split())) for l in het[lig]])
    res[pdb]={'chain':ch,'lig':lig,'n':len(het[lig]),'center':xyz.mean(0).round(2).tolist()}
    open(f'rec/{pdb}_lig_{lig}.pdb','w').writelines(het[lig])
    open(f'rec/{pdb}_{ch}.pdb','w').writelines(prot)
    r=subprocess.run(['mk_prepare_receptor.py','--read_pdb',f'rec/{pdb}_{ch}.pdb','-o',f'rec/{pdb}_{ch}','-p','--allow_bad_res'],capture_output=True,text=True)
    print(pdb,r.stdout.strip().splitlines()[-1:] )
print(res)
import json; json.dump(res,open('rec/kinase_sites.json','w'),indent=1)
