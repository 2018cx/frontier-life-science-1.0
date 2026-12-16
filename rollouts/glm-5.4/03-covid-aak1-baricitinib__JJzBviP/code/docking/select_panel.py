"""A-priori kinase panel for docking baricitinib: NAK family (AAK1 + its paralog GAK), the Janus kinase family
(the labelled targets of baricitinib), and one representative structure per further kinase group taken from a fixed
list chosen before any docking. For each protein the highest-resolution entry that contains a non-polymer ligand
within 8 A of the DFG motif (ATP site) is used."""
import json, gzip, sys, os, numpy as np, requests, pandas as pd
sys.path.insert(0, '/app/analysis/docking')
PANEL = {'AAK1':'Q2M2I8','GAK':'Q9NSY1','JAK1':'P23458','JAK2':'O60674','JAK3':'P52333','TYK2':'P29597',
         'ABL1':'P00519','SRC':'P12931','EGFR':'P00533','MET':'P08581','CDK2':'P24941','MAP2K1':'Q02750','MAPK1':'P28482',
         'AKT1':'P31749','PDPK1':'O15530','MAPK14':'Q16539','PRKAA1':'Q13131','CSF1R':'P07333'}
THREE2ONE = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
def search(acc):
    q = {"query":{"type":"terminal","service":"text","parameters":{"attribute":"rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession","operator":"exact_match","value":acc}},
         "return_type":"entry","request_options":{"paginate":{"start":0,"rows":60},"sort":[{"sort_by":"rcsb_entry_info.resolution_combined","direction":"asc"}],"scoring_strategy":"combined"}}
    r = requests.post('https://search.rcsb.org/rcsbsearch/v2/query', json=q, timeout=60).json()
    return [x['identifier'] for x in r.get('result_set', [])]
def parse_pdb(path):
    atoms = []
    for l in gzip.open(path, 'rt'):
        if l.startswith(('ATOM', 'HETATM')):
            atoms.append((l[0:6].strip(), l[12:16].strip(), l[17:20].strip(), l[21], int(l[22:26]), np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])))
    return atoms
def pick(acc, outdir):
    for pdbid in search(acc):
        p = f'{outdir}/{pdbid}.pdb.gz'
        if not os.path.exists(p):
            open(p, 'wb').write(requests.get(f'https://files.rcsb.org/download/{pdbid}.pdb.gz', timeout=60).content)
        try: atoms = parse_pdb(p)
        except Exception: continue
        prot = [a for a in atoms if a[0] == 'ATOM']
        ADD = {'HOH','GOL','EDO','SO4','PO4','ACT','PEG','PG4','MES','TRS','CL','NA','K','MG','MN','ZN','CA','BR','IOD','DMS','URE','IMD','BME','FLC','MLI','TRS','EPE','PIP','HYD','PE4','PGE','1PE','MRD','NH4','LI'}
        het = [a for a in atoms if a[0] == 'HETATM' and a[2] not in ADD]
        if not het: continue
        # per chain: locate DFG motif, test ligands within 8 A of its Asp
        for ch in sorted(set(a[3] for a in prot)):
            res = {}
            for a in prot:
                if a[3] == ch: res.setdefault(a[4], [a[2], []])[1].append(a[5])
            nums = sorted(res)
            for i in nums:
                if all(k in res for k in (i, i+1, i+2)) and [res[k][0] for k in (i, i+1, i+2)] == ['ASP', 'PHE', 'GLY']:
                    dfg = res[i][1]
                    for lig in sorted(set(h[2] for h in het)):
                        lx = np.array([h[5] for h in het if h[2] == lig and h[3] == ch])
                        if len(lx) and min(np.linalg.norm(lx - c, axis=1).min() for c in dfg) < 8.0:
                            return pdbid, ch, lig
    return None
rows = []
for gene, acc in PANEL.items():
    r = pick(acc, '/app/data/raw/dock/panel'); print(gene, acc, r); rows.append((gene, acc) + r)
pd.DataFrame(rows, columns=['gene','uniprot','pdb','chain','ligand']).to_csv('/app/analysis/tables/docking_panel_structures.csv', index=False)
