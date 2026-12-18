from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import norm

root = Path('/app/analysis')
ldl_cols = ['chromosome','position','effect_allele','other_allele','beta','standard_error','effect_allele_frequency','p_value','rsid','info','neg_log10_p','legacy_id','n','hm_lift','hm_code','variant_id']
ldl = pd.read_csv(root/'data/ldl_ACLY_2Mb.tsv', sep='\t', names=ldl_cols)
ldl = ldl[ldl['info'] >= 0.8].copy()
for group, frame in [('GRCh38 ACLY +/-1 Mb', ldl), ('gene body', ldl[ldl.position.between(41866917,41930542)])]:
    print('LDL',group,'n',len(frame),'best P',frame.p_value.min(),'lead',frame.loc[frame.p_value.idxmin(),['position','rsid','effect_allele','other_allele','beta','standard_error','p_value']].to_dict())

print('LDL p from (beta/SE) check maximum absolute relative error', max(abs(norm.sf(abs(ldl.beta/ldl.standard_error))*2-ldl.p_value)/ldl.p_value))
controls=[]
for gene,position in [('LDLR',11091518),('PCSK9',55039974)]:
    frame=pd.read_csv(root/f'data/ldl_{gene}_interval.tsv',sep='\t',names=ldl_cols)
    frame=frame[frame['info'] >= 0.8]
    row=frame.loc[frame.p_value.idxmin()]
    print('QC calibrator',gene,row.to_dict())
for v in ['gtex_v8','gtex_v10']:
    rows=json.load(open(root/f'data/gtex/ACLY_eqtl_{v}.json'))['data']
    print(v,'rows',len(rows),'tissues with significant',len(set(x['tissueSiteDetailId'] for x in rows)))
    for tissue in ['Liver','Adipose_Visceral_Omentum','Artery_Aorta','Whole_Blood']:
        rows_t=[x for x in rows if x['tissueSiteDetailId']==tissue]
        print(tissue,'N',len(rows_t),'best',min(rows_t,key=lambda x:x['pValue']) if rows_t else None)

# Rebuild burden table: all continuous/binary traits matching broad lipid and ASCVD keywords.
mask_names={
    '70dd6e49-eed6-41b2-8911-4f85c8bfeaf9':'ptv',
    '180e704f-f062-49fc-a136-f78c6a4629fb':'raredmg',
    '84cc217e-4775-4b7d-941c-e226a7641ee5':'flexdmg',
    '1eb77050-d98c-4cdf-a1a7-9dd7b6cf53f8':'syn'}
out=[]
for typ in ['continuous','binary']:
    for mid,records in json.load(open(root/f'data/azphewas_{typ}.json'))['data']['associations'].items():
        if mid not in mask_names: continue
        for r in records:
            name=r['phenotype_name']
            if any(s in name.lower() for s in ['cholesterol','coronary','myocardial infarction','atherosclero','ischaemic heart','ischemic heart']):
                p=r['pvalue']; stats=r['stats']
                out.append({'type':typ,'mask':mask_names[mid], 'trait':name, 'ancestry':r['ancestry'], 'n':r['samples'],'p':p,
                            'effect':stats.get('beta',stats.get('odds_ratio')),
                            'carriers_cases':stats.get('yes_qv',stats.get('qv_cases')),
                            'carriers_controls':stats.get('no_qv',stats.get('qv_controls')),
                            'ctrl_frequency':stats.get('control_frequency'),
                            'cases':stats.get('cases'),'controls':stats.get('controls'),
                            'effect_lo':stats.get('odds_ratio_lci'),'effect_hi':stats.get('odds_ratio_uci')})
burden=pd.DataFrame(out); burden['bonferroni']=np.minimum(1,burden.p*len(burden))
burden.sort_values('p').to_csv(root/'tables/ACLY_PheWAS_lipid_ASCVD.csv',index=False)
print('PheWAS broad initial rows',len(burden),'min p',burden.p.min(),'minimum Bonferroni',burden.bonferroni.min())
print(burden.nsmallest(15,'p')[['type','mask','trait','ancestry','n','p','effect','carriers_cases','carriers_controls','bonferroni']].to_string(index=False))
print('PheWAS well-powered self_report_or_ICD primary set:')
primary=burden[burden.trait.str.contains(r'20002#1473#|Union#I20|Union#I21|Union#I25|30690#Cholesterol|23401#',regex=True)]
print(primary[['type','mask','trait','ancestry','n','p','effect','carriers_cases','carriers_controls']].sort_values('p').to_string(index=False))
for typ in ['continuous','binary']:
    rows=json.load(open(root/f'data/azphewas_{typ}.json'))['data']['associations']['1eb77050-d98c-4cdf-a1a7-9dd7b6cf53f8']
    print('syn negative control',typ,'total rows',len(rows),'min P',min(x['pvalue'] for x in rows),'median P',np.median([x['pvalue'] for x in rows]))

rows=[]
for gene in ['ACLY','ACSS1','ACSS2','ACSS3','SLC27A2','SLC27A5','ACACA','HMGCR','LDLR','PCSK9','SREBF2']:
    for tissue in ['Liver','Artery_Aorta','Muscle_Skeletal','Whole_Blood']:
        data=next(x['data'] for x in json.load(open(root/f'data/gtex/{gene}_expression.json'))['data'] if x['tissueSiteDetailId']==tissue)
        rows.append({'gene':gene,'tissue':tissue,'n':len(data),'mean':np.mean(data),'median':np.median(data),'q1':np.quantile(data,.25),'q3':np.quantile(data,.75)})
pd.DataFrame(rows).to_csv(root/'tables/GTEx_key_expression.csv',index=False)
print('Expression median table:\n',pd.DataFrame(rows).pivot(index='gene',columns='tissue',values='median'))

# Check exact structural identities.
parent=__import__('rdkit.Chem',fromlist=['Chem']).MolFromMolBlock(open(root/'data/pubchem/parent_2d.sdf').read())
coa=__import__('rdkit.Chem',fromlist=['Chem']).MolFromMolBlock(open(root/'data/pubchem/coa_2d.sdf').read())
from rdkit.Chem import rdMolDescriptors
for m in [parent,coa]:
    print('formula',rdMolDescriptors.CalcMolFormula(m),'heavy atoms',m.GetNumHeavyAtoms())
results=[]
for m,label in [(parent,'parent'),(coa,'active_CoA')]:
    matches=[]
    for carbon in range(m.GetNumAtoms()):
        atom=m.GetAtomWithIdx(carbon)
        if atom.GetSymbol()!='C':continue
        linked={b.GetOtherAtom(atom).GetSymbol():b.GetBondType() for b in atom.GetBonds()}
        if linked.get('O')==__import__('rdkit').Chem.BondType.DOUBLE and linked.get('S')==__import__('rdkit').Chem.BondType.SINGLE:
            matches.append(carbon)
    print(label,'thioester C(=O)S matches',matches)
    assert len(matches)==(1 if label=='active_CoA' else 0)

# Basic target protein and structural direct-substrate observations.
for pdb,expected in [('6HXM','COA'),('6Z2H','Q5B'),('9R90','W1K'),('6O0H','LBG')]:
    structure=(root/f'data/pdb/{pdb}.cif').read_text() if (root/f'data/pdb/{pdb}.cif').exists() else ''
    if structure: print(pdb,'contains bempedoic token?', 'bempedoic' in structure.lower(), 'expected ligand code', expected, expected in structure)

print('No common-locus colocalization/MR performed: no valid cis-local LDL GWAS instrument; liver significant-eQTL query is empty.')
