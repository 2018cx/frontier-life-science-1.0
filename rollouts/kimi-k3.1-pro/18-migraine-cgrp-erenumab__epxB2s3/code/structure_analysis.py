"""Structure-only evidence: erenumab contacts, BSA, and peptide overlap.
No docking/literature mechanism/affinity is used. Coordinates are PDB deposited models.
"""
from Bio.PDB import MMCIFParser, Superimposer, Structure, Model, Chain, NeighborSearch
from Bio.PDB.SASA import ShrakeRupley
from scipy.spatial.distance import cdist
import numpy as np, pandas as pd, json, os, csv, gzip, xml.etree.ElementTree as ET
from collections import defaultdict
ROOT='/app/data/raw/structures/'
OUT='/app/analysis/tables/'
os.makedirs(OUT,exist_ok=True)

def load(pdb):return MMCIFParser(QUIET=True).get_structure(pdb,ROOT+pdb+'.cif')[0]
def protein(ch):return [r for r in ch if r.id[0]==' ']
def native(ch):return [r for r in protein(ch) if r.id[1]>=23]
def resname(r, ch, looffset=0):return f'{r.resname}{r.id[1]-looffset}'

def atom_xyz(chains, native_only=False):
    p={};a=[];labels=[]
    for c in chains:
        for r in protein(c):
            if native_only and r.id[1]<23:continue
            for atom in r:
                if atom.element=='H':continue
                a.append(atom.coord);labels.append((c.id,r.id[1],r.resname,atom.name));p[(c.id,r.id[1],atom.name)]=atom.coord
    return np.array(a),labels,p

def contact_rows(xa,ya,native_only=False):
    dx,lx,_=atom_xyz(xa,native_only);dy,ly,_=atom_xyz(ya,native_only)
    d=cdist(dx,dy); pairs=[]
    for i,j in zip(*np.where(d<=5.0)):
        pairs.append({'receptor_chain':lx[i][0],'receptor_resnum':lx[i][1],'receptor_resname':lx[i][2],'receptor_atom':lx[i][3], 'antibody_chain':ly[j][0],'antibody_resnum':ly[j][1],'antibody_resname':ly[j][2],'antibody_atom':ly[j][3],'distance_A':float(d[i,j])})
    return pd.DataFrame(pairs)

# shrink-wrap selection to target residues/chains (keeps full residues and no solvent)
sh=ShrakeRupley(probe_radius=1.4,n_points=960)
def subset_sasa(struct,selection):
    st=Structure.Structure('sub');mo=Model.Model(0);st.add(mo)
    for ch in selection:
        c=Chain.Chain(ch);mo.add(c)
        for r in protein(struct[ch]):
            if r.id[1]<23 and ch in ['C','c','R','r']:continue
            c.add(r.copy())
    sh.compute(st,level='R')
    return {(r.parent.id,r.id[1]):float(r.sasa) for r in st.get_residues()}

s=load('6UMG')
results={'source':'6UMG deposited X-ray coordinates','resolution_A':2.7,'asym_unit_chain_sets':[['H','L','C','R'],['h','l','c','r']]}
contacts=contact_rows([s['C'],s['R']],[s['H'],s['L']])
contacts.to_csv(OUT+'6UMG_contacts_5A.tsv',sep='\t',index=False)
# per-chain min distances and BSA on same complex one at a time
bsa={tag:{'CALCRL':{},'RAMP1':{}} for tag in ['complex1','complex2']}
for rec,fab,rch in [(['C','R'],['H','L'],'complex1'),(['c','r'],['h','l'],'complex2')]:
    both=subset_sasa(s,rec+fab)
    receptor=subset_sasa(s,rec)
    area={ch:sum(max(0,receptor[(ch,k)]-both[(ch,k)]) for k,v in [(r.id[1],r) for r in protein(s[ch]) if r.id[1]>=23]) for ch in rec}
    print('BSA',rch,area,flush=True)
    for ch in rec:
        for r in native(s[ch]):
            bsa[rch]['CALCRL' if ch.upper()=='C' else 'RAMP1'][r.id[1]]=float(max(0,receptor[(ch,r.id[1])]-both.get((ch,r.id[1]),0)))
    results[rch+'_BSA_A2']={'CALCRL':area[rec[0]],'RAMP1':area[rec[1]]}

def summarize_contacts(pairs,label):
    grouped=defaultdict(lambda:{'min_distance_A':999,'contact_pairs_le5A':0,'antibody_residues':set(),'closest_atoms':None})
    for pa in pairs:
        k=(pa['receptor_chain'],pa['receptor_resnum'],pa['receptor_resname'])
        g=grouped[k];g['contact_pairs_le5A']+=1;g['antibody_residues'].add((pa['antibody_chain'],pa['antibody_resnum']))
        if pa['distance_A']<g['min_distance_A']:g['min_distance_A']=pa['distance_A'];g['closest_atoms']=pa['receptor_atom']+'--'+pa['antibody_atom']
    return grouped
for rec,fab,tag in [(['C','R'],['H','L'],'complex1'),(['c','r'],['h','l'],'complex2')]:
    ct=contact_rows([s[ch] for ch in rec],[s[ch] for ch in fab],True)
    g=summarize_contacts(ct.to_dict('records'),tag)
    results[tag]={'contacts_by_chain':{},'contact_table':[]}
    for ch in rec:
        gg={k:v for k,v in g.items() if k[0]==ch};nres=len(gg)
        results[tag]['contacts_by_chain'][ch]={'n_residues_within_5A':nres,'n_atom_pairs_within_5A':sum(v['contact_pairs_le5A'] for v in gg.values())}
    for (ch,num,aa),v in sorted(g.items()):
        result={'receptor_chain':ch,'receptor_residue':aa+str(num),'min_distance_A':v['min_distance_A'],'n_atom_pairs':v['contact_pairs_le5A'],'antibody_residues':';'.join(x+str(y) for x,y in sorted(v['antibody_residues'])),'closest_atoms':v['closest_atoms']}
        results[tag]['contact_table'].append(result)
pdc=pd.DataFrame(results['complex1']['contact_table']);pdc.to_csv(OUT+'6UMG_epitope.tsv',sep='\t',index=False)
for ch in ['C','R']:
 direct=pd.DataFrame(results['complex1']['contact_table']);direct=direct[direct.receptor_chain==ch]
 print('epitope',ch,direct[['receptor_residue','min_distance_A','antibody_residues']].to_dict('records'),flush=True)

# Primary peptide structure; rigid CALCRL fit selected by same-number CA atoms.
p=load('7KNU')
pairs=[(s['C'][i],p['R'][i]) for i in range(33,131) if i in s['C'] and i in p['R'] and 'CA' in s['C'][i] and 'CA' in p['R'][i]]
sup=Superimposer();sup.set_atoms([x['CA'] for x,y in pairs],[y['CA'] for x,y in pairs]);print('ecd_rms',len(pairs),sup.rms,flush=True);sup.apply(p)
results['PDB7KNU_ECD_alignment']={'matched_CA_count':len(pairs),'RMSD_A':float(sup.rms),'note':'Different crystal/cryoEM structure; rigid fit only; not a simultaneous bound complex.'}
rp=np.argmax
for residue_num in [27,35,36,37]:
    pr=p['P'][residue_num]
    near=[]
    for sub,aa in [('CALCRL',s['C'][70]),('CALCRL',s['C'][72]),('CALCRL',s['C'][121]),('CALCRL',s['C'][122]),('RAMP1',s['R'][74]),('RAMP1',s['R'][84])]:
        dist=min(float(np.linalg.norm(a.coord-b.coord)) for a in pr for b in aa if a.element!='H' and b.element!='H')
        near.append({'target':sub,'residue':resname(aa,''),'distance_A':dist})
    results.setdefault('peptide_contacts',{})[f'P{pr.resname}{residue_num}']=near
    print('Peptide contact',residue_num,near,flush=True)

# Physical incompatibility to CDR alpha carbons, not raw atom minima.
# For every peptide CA, measure to known CDR CA and report most severe centers and counts.
cdr_ranges={'H':[(26,35),(50,58),(95,114)],'L':[(24,34),(50,56),(89,97)]}
centres=[];labels=[]
for r in protein(p['P']):
    if r.id[1] not in range(27,38):continue
    for ch in ['H','L']:
        for a,b in cdr_ranges[ch]:
            for i in range(a,b+1):
                if i in s[ch]:
                    br=s[ch][i]
                    d=float(np.linalg.norm(r['CA'].coord-br['CA'].coord))
                    centres.append({'peptide_residue':pr.resname+str(residue_num) if False else r.resname+str(r.id[1]),'antibody_residue':br.resname+str(i),'antibody_chain':ch,'CA_distance_A':d})
pc=pd.DataFrame(centres).sort_values('CA_distance_A');pc.to_csv(OUT+'7KNU_align_6UMG_CDR_CA_distances.tsv',sep='\t',index=False)
print('closest_CA',pc.head(20).to_dict('records'),flush=True)
results['closest_CDR_CA_pairs']=pc.head(20).to_dict('records')

# Peptide/CALCRL contacts in the 6UMG-aligned frame. These are cross-frame
# distances, not native contacts. See peptide_overlap.py for own-frame measurements.
arr=[]
for r in protein(p['P']):
    for rr in protein(p['R']):
        if rr.id[1]>133:continue
        d=min(float(np.linalg.norm(a.coord-b.coord)) for a in r for b in rr if a.element!='H' and b.element!='H')
        if d<=5:arr.append({'peptide_residue':r.resname+str(r.id[1]),'receptor_residue':rr.resname+str(rr.id[1]),'min_heavy_atom_distance_A':d})
pd.DataFrame(arr).to_csv(OUT+'7KNU_CGRP_CALCRL_native_contacts.tsv',sep='\t',index=False)
results['Phe37_native_receptor_contacts']=[a for a in arr if a['peptide_residue']=='PHE37']
print('Phe37 native receptor contacts',results['Phe37_native_receptor_contacts'],flush=True)
# CALCRL versus ramp geometry in different apo-receptor file 3N7P and ternary bound structure
apo=load('3N7P')
pairs=[(s['C'][i],apo['A'][i]) for i in range(33,129) if i in s['C'] and i in apo['A'] and 'CA' in s['C'][i] and 'CA' in apo['A'][i]]
sup=Superimposer();sup.set_atoms([x['CA'] for x,y in pairs],[y['CA'] for x,y in pairs]);print('apo ECD rms',len(pairs),sup.rms,flush=True);sup.apply(apo)
results['PDB3N7P_ECD_alignment']={'matched_CA_count':len(pairs),'RMSD_A':float(sup.rms)}
# matched CALCRL-RAMP1 CA separation to check scaffold alignment stability
results['scaffold_apo_vs_complex']={'CALCRL_CA_median_A':float(np.median([np.linalg.norm(s['C'][i]['CA'].coord-apo['A'][i]['CA'].coord) for i in range(33,129) if i in s['C'] and i in apo['A'] and 'CA' in s['C'][i] and 'CA' in apo['A'][i]]))}

# Deposit-derived validation checks
qc=json.load(open(ROOT+'6UMG.json'))
results['X_ray_refinement']={k:qc['refine'][0][k] for k in ['ls_R_factor_R_work','ls_R_factor_R_free','ls_d_res_high']}
root=ET.parse(gzip.open(ROOT+'6UMG_validation.xml.gz','rt')).getroot()
for el in root:
    if el.tag.endswith('Entry'):
        results['validation_entry']=dict(el.attrib)
density=[]
for el in root.iter():
    if el.tag.endswith('ModelledSubgroup') and 'rscc' in el.attrib:
        density.append({'chain':el.attrib['chain'],'residue':int(el.attrib['resnum']),'rscc':float(el.attrib['rscc'])})
pd.DataFrame(density).to_csv(OUT+'6UMG_residue_density_fit.tsv',sep='\t',index=False)
submerged=pd.DataFrame(density)
submerged=submerged[submerged.chain.isin(['C','R'])]
pdc['residue']=pdc.receptor_residue.str.extract(r'(\d+)').astype(int)
comparing=submerged.merge(pdc[['receptor_chain','residue']],left_on=['chain','residue'],right_on=['receptor_chain','residue'])
interi=set(zip(comparing.chain,comparing.residue))
other=submerged[[not ((j['chain'],j['residue']) in interi) for j in submerged.to_dict('records')]]
results['density_fit_controls']={'interface_n':len(comparing),'interface_rscc_median':float(comparing.rscc.median()),'other_CALCRL_RAMP1_n':len(other),'other_CALCRL_RAMP1_rscc_median':float(other.rscc.median())}
print('density fits',results['density_fit_controls'],flush=True)
# chain-sequence consistency against Fab-only deposits, with full deposited sequences
seqs={}
for pdb in ['6UMG','6UMH','6UMI','6UMJ']:
    fn=ROOT+pdb+'_entity1.json'
    if os.path.exists(fn):
        e=json.load(open(fn));seqs[pdb+':heavy']=e['entity_poly']['pdbx_seq_one_letter_code_can']
    fn=ROOT+pdb+'_entity2.json'
    if os.path.exists(fn):
        e=json.load(open(fn));seqs[pdb+':light']=e['entity_poly']['pdbx_seq_one_letter_code_can']
results['antibody_length_and_identity']={}
for k,v in seqs.items():
    ref=seqs['6UMG:'+k.split(':')[-1]]
    results['antibody_length_and_identity'][k]={'length':len(v),'exact_6UMG_identity':v==ref}

json.dump(results,open(OUT+'structure_results.json','w'),indent=2)
print('structure_analysis_complete',flush=True)
