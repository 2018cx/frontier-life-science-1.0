"""Aggregate PA sequence conservation, reference structure geometry and trial summaries."""
import gzip
import itertools
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET

from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.Align.substitution_matrices import load
from Bio.PDB import MMCIFParser, Superimposer
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
import numpy as np

ROOT = Path(__file__).resolve().parent / 'raw'
ALIGN = PairwiseAligner(mode='global', substitution_matrix=load('BLOSUM62'),
                       open_gap_score=-11, extend_gap_score=-1)
END = 197


def pair_map(a,b):
    return ALIGN.align(a,b)[0].indices


def summarize(title, v):
    print(title, 'min/median/max', ' '.join(f'{x:.3f}' for x in (min(v),np.median(v),max(v))))


def sequences():
    selected = {}
    for kind, ref_id in [('a','C3W5S0'), ('b', 'Q5V8Z9')]:
        reviewed = list(SeqIO.parse(ROOT / f'pa_{kind}_reviewed.fasta', 'fasta'))
        extra = [SeqIO.read(ROOT / f'{acc}.fasta', 'fasta') for acc in ['Q9QLI5', 'Q9QLI4', 'Q5V8Z9']] if kind == 'b' else []
        records = reviewed + extra
        reference = str(next(r.seq for r in records if r.id.split('|')[1] == ref_id))
        selected[kind] = reference
        domains = []
        for s in sorted({str(r.seq) for r in records}):
            i,j = pair_map(reference,s)
            keep = (0 <= i) & (i < END)
            projected = ''.join(s[k] if k >= 0 else '-' for k in j[keep])
            if len(projected) != END or not re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+',projected):
                continue
            domains.append(projected)
        unique = sorted(set(domains))
        coverage = sorted({v for r in reviewed for v in re.findall(r'H\d+N\d+',r.description)})
        print(f'{kind.upper()}: reviewed={len(reviewed)}, added={len(extra)}, unique full accepted={len(domains)}, unique projected domains={len(unique)}, listed subtypes={len(coverage)}')
        if coverage:
            print('  subtype labels:', ', '.join(coverage))
        fixed = sum(len(set(col)) == 1 for col in zip(*unique))
        print(f'  unanimous reference columns among unique domains: {fixed}/{END}')
        summarize('  % identity between unique projected domains', [100*sum(x==y for x,y in zip(a,b))/END for a,b in itertools.combinations(unique,2)])
    a,b = selected['a'][:END],selected['b'][:END]
    i,j = pair_map(a,b)
    pairs=[(int(x),int(y)) for x,y in zip(i,j) if x>=0 and y>=0]
    print('A vs B representative domain: paired/identical/alignment columns:', len(pairs), sum(a[x]==b[y] for x,y in pairs),len(i))
    return pairs


def structures(pairs):
    parser = MMCIFParser(QUIET=True)
    xyz = {code:parser.get_structure(code,ROOT/f'{code}.cif')[0] for code in ['6fs6','6fs8','2w69','5fml','4wsa']}
    for code in xyz:
        c = MMCIF2Dict(str(ROOT/f'{code}.cif'))
        lig = []
        for chain in xyz[code]:
            drug = [r for r in chain if r.resname=='E4Z']
            for r in drug:
                atoms = [a for a in r if a.element=='O']
                mang = [a for res in chain for a in res if a.element=='MN']
                contacts = [(m,o,float(m-o)) for m in mang for o in atoms if m-o <= 2.6]
                lig.append(contacts)
        print(code,'resolution',c['_refine.ls_d_res_high'][0], 'baloxavir sites',len(lig))
        if lig:
            for contacts in lig:
                assert len({m.id + str(m.parent.id) for m,_,_ in contacts})==2
                assert len({o.id for _,o,_ in contacts})==3
                assert len(contacts)==4
            summarize('  O–Mn Å over all sites', [d for contacts in lig for _,_,d in contacts])
            root=ET.fromstring(gzip.open(ROOT/f'{code}_validation.xml.gz').read())
            summarize('  archive ligand real-space correlation', [float(a.get('rscc')) for a in root.iter() if a.get('resname')=='E4Z'])
    def overlap(ca,cb,pairs):
        def atom_map(c):
            return {r.id[1]:r['CA'] for r in c if r.id[0]==' ' and 'CA' in r}
        ra, rb = atom_map(ca),atom_map(cb)
        paired = [(ra[x],rb[y]) for x,y in pairs if x in ra and y in rb]
        sup=Superimposer()
        sup.set_atoms(*zip(*paired))
        print(f'  {ca.parent.parent.id}/{ca.id} vs {cb.parent.parent.id}/{cb.id}: {len(paired)} paired CA; RMSD {sup.rms:.3f} Å')
        metals = lambda c: [a.coord for r in c for a in r if a.element in {'MN','MG'}]
        left, right = metals(ca), metals(cb)
        if left and right:
            rot, shift = sup.rotran
            print('    metal sites:', len(left),len(right), '; nearest metal in bound reference (Å):',
                  sorted(round(min(np.linalg.norm(p-(q@rot+shift)) for p in left),2) for q in right))
    native_pairs = [(i,i) for i in range(1,END+1)]
    overlap(xyz['6fs6']['A'],xyz['6fs8']['A'],[(i+1,j+1) for i,j in pairs])
    overlap(xyz['6fs6']['A'],xyz['2w69']['A'],native_pairs)
    overlap(xyz['6fs8']['A'],xyz['5fml']['B'],native_pairs)
    overlap(xyz['6fs8']['A'],xyz['4wsa']['A'],native_pairs)
    print('  4WSA chain identifiers with modelled coordinates:', ','.join(c.id for c in xyz['4wsa']))


def chemistry():
    c = MMCIF2Dict(str(ROOT / 'E4Z.cif'))
    key = dict(zip(c['_pdbx_chem_comp_descriptor.type'],c['_pdbx_chem_comp_descriptor.descriptor']))['InChIKey']
    print('PDB E4Z',key)
    for n in ['baloxavir','baloxavir_marboxil']:
        mol=Chem.SDMolSupplier(str(ROOT/f'{n}.sdf'))[0]
        k=Chem.MolToInchiKey(mol)
        print(n,mol.GetProp('PUBCHEM_COMPOUND_CID'),rdMolDescriptors.CalcMolFormula(mol),k,'exact key match',key==k)


def trial(code):
    d = json.loads((ROOT/f'{code}.json').read_text())
    design=d['protocolSection']['designModule']['designInfo']
    print(code, design['allocation'], design['maskingInfo']['masking'])
    results=d['resultsSection']
    subtype = next(m for m in results['baselineCharacteristicsModule']['measures'] if m['title'].startswith('Influenza Virus '))
    for cat in subtype['classes'][0]['categories']:
        total=next(m['value'] for m in cat['measurements'] if m['groupId']=='BG003')
        print('  enrollment',cat['title'],total)
    outcomes=results['outcomeMeasuresModule']['outcomeMeasures']
    for o in [outcomes[0],next(o for o in outcomes if o['title'].startswith('Time to Cessation of Viral Shedding Determined by Virus Titer'))]:
        groups={g['id']:g['title'] for g in o['groups']}
        ms={groups[m['groupId']]:m for m in o['classes'][0]['categories'][0]['measurements']}
        drug=next(k for k in ms if k.startswith('Baloxavir'))
        print(' ',o['title'],'; unit:',o['unitOfMeasure'],'; arm median [bounds]:',[(k,m['value'],m.get('lowerLimit'),m.get('upperLimit')) for k,m in ms.items()])
        print('  placebo minus drug median (descriptive):',round(float(ms['Placebo']['value'])-float(ms[drug]['value']),2))
    o = next(o for o in outcomes if o['title'].startswith('Percentage of Participants With Positive Influenza Virus Titer'))
    groups = {g['id']:g['title'] for g in o['groups']}
    day = next(c for c in o['classes'] if c['title']=='Day 2')
    denominators = {m['groupId']:int(m['value']) for m in day['denoms'][0]['counts']}
    totals = {m['groupId']:int(m['value']) for m in o['denoms'][0]['counts']}
    rates = {}
    for m in day['categories'][0]['measurements']:
        key, percent = m['groupId'], float(m['value'])
        n, N = denominators[key], totals[key]
        plausible = [x for x in range(n+1) if abs(x/n*100-percent)<0.050000001]
        assert len(plausible)==1, plausible
        x = plausible[0]
        rates[groups[key]] = (x/n, x/N, (x+N-n)/N)
        print(f'  Day 2 {groups[key]}: {x}/{n} positive ({percent}%), outcome population {N}; bounds with all unobserved negative/positive: {100*x/N:.2f} to {100*(x+N-n)/N:.2f}%')
    drug = next(k for k in rates if k.startswith('Baloxavir'))
    a,p = rates[drug], rates['Placebo']
    print(f'  Day 2 drug minus placebo: {100*(a[0]-p[0]):.2f} percentage points; missing outcome bounds {100*(a[1]-p[2]):.2f} to {100*(a[2]-p[1]):.2f}')

if __name__ == '__main__':
    chemistry()
    structures(sequences())
    for code in ['NCT02954354','NCT02949011']:
        trial(code)
