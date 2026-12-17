#!/usr/bin/env python3
"""Reproducible variant and structure analysis for MYH7–HCM and mavacamten–MYH7."""
from pathlib import Path
import json, time, re, gzip
import requests
from collections import Counter, defaultdict
from Bio.PDB import MMCIFParser, is_aa
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Align import PairwiseAligner
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
import numpy as np

ROOT=Path(__file__).resolve().parent
DATA=ROOT/'data'; DATA.mkdir(exist_ok=True)
S=requests.Session(); S.headers['User-Agent']='MYH7 evidence reconstruction/1.0 (research analysis)'

def get(url, **kwargs):
    r=S.get(url, timeout=120, **kwargs); r.raise_for_status(); return r

def clinvar_download():
    out=DATA/'clinvar_MYH7_esummary.json'
    if out.exists(): return json.loads(out.read_text())
    base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
    q=get(base+'esearch.fcgi',params={'db':'clinvar','term':'MYH7[gene]','retmode':'json','retmax':10000}).json()
    ids=q['esearchresult']['idlist']
    print(f'ClinVar esearch MYH7[gene]: {q["esearchresult"]["count"]} IDs; retrieved {len(ids)}')
    records={}
    for i in range(0,len(ids),200):
        j=get(base+'esummary.fcgi',params={'db':'clinvar','id':','.join(ids[i:i+200]),'retmode':'json'}).json()['result']
        records.update({k:v for k,v in j.items() if k!='uids'})
        time.sleep(.36)
    out.write_text(json.dumps({'query':q['esearchresult']['count'],'records':records},separators=(',',':')))
    return json.loads(out.read_text())

def traits(rec):
    return [
        tr.get('trait_name','')
        for tr in rec.get('germline_classification',{}).get('trait_set',[])
        if tr.get('trait_name')
    ]

def clinvar_analysis():
    d=clinvar_download(); recs=d['records']; hcm=[]
    cls=Counter(); rev=Counter(); cons=Counter(); phenos=Counter(); stars=Counter();
    hcmclass=Counter(); hcmreview=Counter(); hcmcons=Counter(); hcmpositions=Counter()
    hcm_missense_class=Counter(); hcm_plp_review=Counter()
    hcm_nonhcm=Counter(); raw_changes=[]
    for uid,r in recs.items():
        genes={str(g.get('geneid')) for g in r.get('genes',[])} | {str(g.get('symbol')) for g in r.get('genes',[])}
        if '4625' not in genes and 'MYH7' not in genes: continue
        g=r.get('germline_classification',{})
        desc=g.get('description','not provided')
        classification=desc.lower()
        cls[desc]+=1; rev[g.get('review_status','not provided')]+=1
        t=traits(r);
        for x in t: phenos[x]+=1
        cons.update(r.get('molecular_consequence_list',[]))
        status=g.get('review_status','')
        star=0
        if 'practice guideline' in status.lower(): star=4
        elif 'reviewed by expert panel' in status.lower(): star=3
        elif 'multiple submitters' in status.lower() and 'no conflicts' in status.lower(): star=2
        elif 'criteria provided' in status.lower(): star=1
        stars[star]+=1
        is_hcm=any('hypertrophic cardiomyopathy' in x.lower() for x in t)
        if is_hcm:
            hcm.append(r); hcmclass[desc]+=1; hcmreview[status]+=1; hcmcons.update(r.get('molecular_consequence_list',[]))
            if 'missense variant' in r.get('molecular_consequence_list',[]):
                hcm_missense_class[desc]+=1
            if classification in ('pathogenic','likely pathogenic','pathogenic/likely pathogenic'):
                hcm_plp_review[status]+=1
            for vs in r.get('variation_set',[]):
                pc=vs.get('protein_change') or r.get('protein_change') or ''
                m=re.search(r'(?:p\.)?([A-Z])(?:[a-z]{2,3})?(\d+)',pc)
                if m: hcmpositions[int(m.group(2))]+=1
                raw_changes.append((r.get('accession',''),pc,desc,status))
        elif any('dilated cardiomyopathy' in x.lower() for x in t):
            hcm_nonhcm['dilated cardiomyopathy'] += 1
    # one aggregate current summary record per ClinVar variation accession. These are assertion records, not independent patients.
    print('\nCLINVAR')
    print('raw query: MYH7[gene]')
    print(f'records returned and parsed: {len(recs)}')
    print(f'records whose germline trait set includes hypertrophic cardiomyopathy: {len(hcm)}')
    print('HCM germline classifications:',json.dumps(hcmclass,sort_keys=True))
    print('HCM review statuses:',json.dumps(hcmreview,sort_keys=True))
    print('HCM missense-only classifications:',json.dumps(hcm_missense_class,sort_keys=True))
    print('HCM P/LP review statuses:',json.dumps(hcm_plp_review,sort_keys=True))
    plp=sum(n for label,n in hcmclass.items() if label.lower() in ('pathogenic','likely pathogenic','pathogenic/likely pathogenic'))
    missense_plp=sum(n for label,n in hcm_missense_class.items() if label.lower() in ('pathogenic','likely pathogenic','pathogenic/likely pathogenic'))
    missense_total=sum(n for n in hcm_missense_class.values())
    print(f'HCM aggregate P/LP records: {plp}/{len(hcm)} ({100*plp/len(hcm):.1f}%); missense P/LP records: {missense_plp}/{missense_total}')
    print('HCM molecular consequences:',json.dumps(hcmcons,sort_keys=True))
    print('all MYH7 classifications:',json.dumps(cls,sort_keys=True))
    print('all MYH7 review-star proxy counts 0-4:',json.dumps(stars,sort_keys=True))
    print('other MYH7 records labeled dilated cardiomyopathy (control phenotype):',hcm_nonhcm['dilated cardiomyopathy'])
    print('HCM protein-change records parsable:',sum(hcmpositions.values()),'unique aa positions:',len(hcmpositions))
    print('HCM most represented protein positions:',hcmpositions.most_common(12))
    # retain source-level details for audit and transparent caveat on ClinVar assertions
    (DATA/'clinvar_MYH7_HCM_assertions.tsv').write_text('accession\tprotein_change\tclassification\treview_status\n'+'\n'.join('\t'.join(map(str,x)) for x in raw_changes)+'\n')

def standard_residues(chain):
    return [r for r in chain.get_residues() if is_aa(r, standard=False) and r.resname not in ('MSE',)]

def chain_sequence(chain):
    return ''.join(seq1(r.resname, custom_map={'MSE':'M'}) for r in standard_residues(chain))

def heavy_atoms(residues):
    ats=[]
    for r in residues:
        ats.extend([a for a in r.get_atoms() if a.element not in ('H','D')])
    return ats

def target_chain(d, entityid):
    # PDB metadata sequence-to-UniProt references identify human MYH7 as P12883.
    return 'P12883' in d.get('_struct_ref.pdbx_db_accession',[]) and 'Homo sapiens' in d.get('_entity_src_gen.pdbx_gene_src_scientific_name',[])

def structure_analysis():
    ids=['9GZ1','9GZ2','9YP9','9YR7','8ACT']
    parser=MMCIFParser(QUIET=True); summaries=[]; parsed={}
    refpath=DATA/'P12883.fa'
    if not refpath.exists(): refpath.write_bytes(get('https://rest.uniprot.org/uniprotkb/P12883.fasta').content)
    canonical=''.join(x.strip() for x in refpath.read_text().splitlines() if not x.startswith('>'))
    aligner=PairwiseAligner(); aligner.mode='global'; aligner.match_score=2; aligner.mismatch_score=-1
    aligner.open_gap_score=-10; aligner.extend_gap_score=-0.5
    print('\nSTRUCTURES')
    for pdb in ids:
        path=DATA/f'{pdb}.cif'
        if not path.exists():
            rr=get(f'https://files.rcsb.org/download/{pdb}.cif'); path.write_bytes(rr.content)
        d=MMCIF2Dict(str(path)); parsed[pdb]=(d,parser.get_structure(pdb,str(path)))
        title=d.get('_struct.title',[''])[0].replace('\n',' ')
        is_human=target_chain(d,'1')
        # ligand code comes from annotated non-polymer entity named mavacamten.
        ligand_entities=[d['_entity.id'][i] for i,x in enumerate(d.get('_entity.pdbx_description',[])) if 'mavacamten' in x.lower()]
        ligand_codes=sorted(set(c for c in d.get('_atom_site.label_comp_id',[]) if c=='XB2'))
        ligand_atoms=[]; protein_atoms=[]; residue_contacts=defaultdict(set); min_by_res={}
        struct=parsed[pdb][1]
        for chain in struct[0]:
            residues=standard_residues(chain)
            seq=chain_sequence(chain)
            # Map human MYH7 chain from polymer sequence / gene+species annotations.
            if is_human and chain.id in d.get('_struct_asym.id',[]):
                # entity id by asym identifier, then match reference accession and gene.
                asym=chain.id
                # MMCIF label_asym and auth chain differ; verify via sequence identity to canonical MYH7.
            for res in residues: protein_atoms.extend([a for a in res if a.element not in ('H','D')])
        lig_res=[]
        for chain in struct[0]:
            for r in chain:
                if r.resname=='XB2': lig_res.append((chain,r))
        # Identify target protein chains by exact sequence metadata relation where entity is entity 1 (MYH7), resolve asym from atom-site table.
        target_entity=''
        for i,e in enumerate(d.get('_entity.id',[])):
            if 'myosin-7' in d.get('_entity.pdbx_description',[])[i].lower(): target_entity=e; break
        target_asym=[]
        for asym,e in zip(d.get('_struct_asym.id',[]),d.get('_struct_asym.entity_id',[])):
            if e==target_entity: target_asym.append(asym)
        target_chains=[]
        for c in struct[0]:
            if c.id in target_asym: target_chains.append(c)
        identity=[]
        for c in target_chains:
            seq=chain_sequence(c); aln=aligner.align(canonical,seq)[0]
            aligned=0; matches=0
            for (r0,r1),(s0,s1) in zip(*aln.aligned):
                n=min(r1-r0,s1-s0); aligned+=n
                matches+=sum(canonical[r0+k]==seq[s0+k] for k in range(n))
            identity.append((c.id, matches, aligned, len(seq), len(canonical)))
        ligats=heavy_atoms([r for c,r in lig_res])
        targats=heavy_atoms([r for c in target_chains for r in standard_residues(c)])
        if ligats and targats:
            mat=cdist(np.array([a.coord for a in ligats]),np.array([a.coord for a in targats]))
            close=np.where(mat<=4.0)
            contacting={}
            for ia,ip in zip(*close):
                a=targats[ip]; key=(a.get_parent().get_parent().id,a.get_parent().id[1],a.get_parent().resname)
                contacting.setdefault(key,[]).append(float(mat[ia,ip]))
            for (chainid,num,resname),ds in contacting.items():
                summaries.append((pdb,chainid,num,resname,len(ds),min(ds)))
            min_dist=float(mat.min()); contacts=len(contacting)
        else: min_dist=float('nan'); contacts=0
        per_site=[]
        for lc,lr in lig_res:
            same=[c for c in target_chains if c.id==lc.id]
            la=heavy_atoms([lr]); pa=heavy_atoms([r for c in same for r in standard_residues(c)])
            if la and pa:
                dm=cdist(np.array([a.coord for a in la]),np.array([a.coord for a in pa]))
                ix=np.where(dm<=4.0); residues={(pa[j].get_parent().id[1],pa[j].get_parent().resname) for j in ix[1]}
                per_site.append((lc.id,len(residues),float(dm.min())))
        # Bound-state ligand versus nucleotide distance is a structural, not functional, readout.
        nucleotide_dist=[]
        for c in struct[0]:
            for r in c:
                if r.resname in ('ADP','ATP','ANP','AMPPNP'):
                    na=heavy_atoms([r])
                    if ligats and na: nucleotide_dist.append(float(cdist(np.array([a.coord for a in ligats]),np.array([a.coord for a in na])).min()))
        print(f'{pdb}: human_MYH7={is_human}, MYH7_asym={target_asym}, chain-sequence identity vs P12883 (chain, exact/overlap, chain length, ref length)={identity}, mavacamten_entity={ligand_entities}, ligand_code={ligand_codes}, ligand_atoms={len(ligats)}, target contacts <=4A total={contacts}, per-site (chain,residues,min A)={per_site}, min target-ligand={min_dist:.2f}A, min ligand-ADP={min(nucleotide_dist) if nucleotide_dist else None}')
        if pdb in ('9GZ1','8ACT') and len(target_chains)>=2:
            a=heavy_atoms(standard_residues(target_chains[0])); b=heavy_atoms(standard_residues(target_chains[1]))
            dm=cdist(np.array([x.coord for x in a]),np.array([x.coord for x in b]))
            pairs=np.where(dm<=5.0)
            residue_pairs={(a[i].get_parent().id[1],b[j].get_parent().id[1]) for i,j in zip(*pairs)}
            print(f'{pdb}: heavy-chain A/B interface <=5A: {len(residue_pairs)} residue pairs, {len(pairs[0])} atom pairs; minimum={dm.min():.2f}A')
    out=DATA/'mavacamten_MYH7_contacts.tsv'
    out.write_text('pdb\tchain\tauthor_residue\tresname\theavy_atom_pairs_le4A\tmin_distance_A\n'+'\n'.join('\t'.join(map(str,x)) for x in summaries)+'\n')
    # Compare drug-bound human IHM structures with deposited human drug-free folded-back model using residue-number overlap only as a descriptive state comparison.
    print('Contact tables written:',out.name,'rows=',len(summaries))

def chemistry_check():
    try:
        from rdkit import Chem
        from rdkit.Chem import rdMolDescriptors
    except Exception as e:
        print('RDKit unavailable',e); return
    for f in ['mava.sdf','XB2.sdf']:
        p=DATA/f
        if not p.exists():
            u=('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/117761397/SDF' if f=='mava.sdf' else 'https://files.rcsb.org/ligands/download/XB2_ideal.sdf')
            p.write_bytes(get(u).content)
        m=Chem.SDMolSupplier(str(p),removeHs=True)[0]
        print('CHEM',f,'formula=',rdMolDescriptors.CalcMolFormula(m),'heavy_atoms=',m.GetNumHeavyAtoms(),'inchikey=',Chem.MolToInchiKey(m),'canonical_smiles=',Chem.MolToSmiles(m))

def main():
    clinvar_analysis(); structure_analysis(); chemistry_check()
if __name__=='__main__': main()
