import numpy as np
from collections import Counter

def parse_cif_cols(path):
    # read loop containing atom_site as list of rows
    lines=open(path).read().splitlines(); loops=[]; i=0
    while i<len(lines):
        if lines[i].strip()=='loop_':
            i+=1; cols=[]
            while i<len(lines) and lines[i].startswith('_'):
                cols.append(lines[i].strip()); i+=1
            rows=[]
            while i<len(lines) and lines[i].strip() and not lines[i].startswith(('loop_','_','data_')):
                # simplistic shlex handles quoted fields
                import shlex
                try: rows.append(shlex.split(lines[i]))
                except: rows.append([])
                i+=1
            if any(c.startswith('_atom_site.') for c in cols): return cols,rows
        else: i+=1
    raise Exception('no atoms')

def atoms(path):
    cols,rows=parse_cif_cols(path)
    idx={c:j for j,c in enumerate(cols)}
    out=[]
    for r in rows:
        if len(r)<len(cols): continue
        if r[idx['_atom_site.group_PDB']]=='ATOM': continue
        alt=r[idx['_atom_site.label_alt_id']]
        if alt not in ('.','A'): continue
        out.append((r[idx['_atom_site.label_comp_id']],r[idx['_atom_site.label_asym_id']],r[idx['_atom_site.label_seq_id']],r[idx['_atom_site.label_atom_id']],r[idx['_atom_site.type_symbol']],float(r[idx['_atom_site.Cartn_x']]),float(r[idx['_atom_site.Cartn_y']]),float(r[idx['_atom_site.Cartn_z']]),r[idx['_atom_site.auth_asym_id']],r[idx['_atom_site.auth_seq_id']],r[idx['_atom_site.pdbx_PDB_ins_code']]))
    return out

for f in ['6Y3C','4PH9','1EQG','3N8Z']:
    p=f'/app/analysis/pdb/{f}.cif'
    try:
      a=atoms(p)
    except Exception as e:
      print(f,'err',e); continue
    ligs=Counter(x[0] for x in a)
    print('\n',f,ligs.most_common(20))
    # print non-standard residues (excluding common glycans/water etc)
    known={'HOH','NAG','FUC','BMA','MAN','NDG','SO4','PO4','CL','NA','MG','CA','ZN','K','GOL','EDO','PEG','PGE'}
    print('interesting:',[(k,v) for k,v in ligs.items() if k not in known])
