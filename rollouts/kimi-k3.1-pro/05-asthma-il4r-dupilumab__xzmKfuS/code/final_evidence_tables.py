"""Conservative, final numeric summaries used by report.md."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import chi2,norm

ROOT=Path('/app')
out=ROOT/'analysis/tables'
out.mkdir(exist_ok=True)
labels={'QTD001000':'INTERVAL whole blood (n=4729)','QTD000356':'GTEx v10 blood (n=800)',
        'QTD000271':'GTEx v10 lung (n=601)','QTD000891':'OneK1K CD4 TCM (n=997)'}
fg=pd.read_csv(ROOT/'data/intermediate/finggene_asthma_chr16_26.6-28.6.tsv',sep='\t')
lead=fg.loc[fg.mlogp.idxmax()]
print('ASTHMA_LEAD',lead.to_dict())
print('ASTHMA_P_FROM_MLOGP',10**(-lead.mlogp))

snp_rows=[];association=[];coloc=[]
for dataset,label in labels.items():
    s=pd.read_csv(ROOT/f'data/intermediate/{dataset}_IL4R_exact_matched.tsv',sep='\t')
    r=s[s.rsid=='rs8060025'].iloc[0]
    effect=r.beta/r.beta_gwas
    # First-stage-delta SE; avoid denominator-exposure SE proliferation.
    se=abs(effect)*r.se_gwas/r.beta
    record={'dataset':label,'variant':r.rsid,'expr_beta':r.beta,'expr_SE':r.se,
            'expr_P':r.pvalue,'asthma_logOR':r.beta_gwas,'asthma_SE':r.se_gwas,'asthma_P':r.p_gwas,
            'asthma_OR_per_ALT':np.exp(r.beta_gwas),'MR_logOR_per_expr_unit':effect,
            'MR_SE_first_stage_delta':se,'MR_OR_per_expr_unit':np.exp(effect),
            'MR_OR_lo95':np.exp(effect-1.96*se),'MR_OR_hi95':np.exp(effect+1.96*se)}
    snp_rows.append(record)
    loc=s[s.position.between(27288668,27389778)]
    strong=loc[loc.pvalue<1e-4]
    association.append({'dataset':label,'n_local':len(loc),'n_eQTL_P_lt_1e_4':len(strong),
                        'same_negative_direction':sum(strong.beta*strong.beta_gwas<0),
                        'same_negative_direction_asthma_P_lt_01':sum((strong.beta*strong.beta_gwas<0)&(strong.p_gwas<.01))})
    c=pd.read_csv(ROOT/'data/intermediate/coloc_reaudit.tsv',sep='\t')
    x=c[(c.dataset==dataset)&(c.gene=='IL4R')&(c.scope=='IL4R_gene_25kb')].iloc[0]
    coloc.append({'dataset':label,'n_variants':x.n,'PP3_different':x.PP3_different,
                  'PP4_shared':x.PP4_shared})
    # At a missense locus expression and asthma are not zero; not an eQTL instrument.
    if dataset=='QTD001000':
        missense=s[s.rsid=='rs1801275'].iloc[0]
        print('MISSENSE_CAUTION',missense[['rsid','beta','se','pvalue','beta_gwas','se_gwas','p_gwas']].to_dict())
for filename,rows in [('final_single_snp.tsv',snp_rows),('final_direction_counts.tsv',association),('final_coloc.tsv',coloc)]:
    pd.DataFrame(rows).to_csv(out/filename,sep='\t',index=False)
    print('\n',filename);print(pd.DataFrame(rows).to_string(index=False))

s=json.loads((ROOT/'data/intermediate/structural_summary.json').read_text())
ab=set(s['6WGL_dupilumab_heavy']['receptor_contacts'])|set(s['6WGL_dupilumab_light']['receptor_contacts'])
print('DIRECT_CONTACTS')
for key in ['6WGL_dupilumab_heavy','6WGL_dupilumab_light','3BPN_IL4','3BPO_IL13']:
    print(key,len(s[key]['receptor_contacts']),s[key]['minimum_A'])
for key in ['3BPN','3BPO']:
    print(key,'Nca',s[key]['n_ca'],'RMSD',s[key]['rmsd_A'],'minimum_clash',s[key]['minimum_Fab_to_ligand_A'],'overlap',s[key]['overlap'])
print('ANTIBODY_CONTACT_UNION',len(ab),sorted(ab))
for pdb,ligand in [('3BPN','3BPN_IL4'),('3BPO','3BPO_IL13')]:
    ligand_contacts=set(s[ligand]['receptor_contacts'])
    overlap=set(s[pdb]['overlap'])
    fit_common=s[pdb]['ligand_contact_residues_identical_to_antibody_titr']
    print('INTERFACE_FRACTIONS',pdb,'antibody_overlap_count',len(ab & ligand_contacts),
          'fraction_of_ligand_contacts',len(ab & ligand_contacts)/len(ligand_contacts),
          'fit_ligand_common_overlap_fraction',len(overlap)/len(fit_common))
    assert ab & ligand_contacts==overlap
    mismatches=[r for r in ligand_contacts if r not in set(s[pdb]['all_ligand_contacts_at_antibody_number'])]
    print('CONSTRUCT_MISMATCH_CONTACTS',pdb,mismatches)


# Direction-sensitivity of exact LD-pruned estimates. Saved current_ld_mr.tsv
# includes each weak-instrument selection and the tail diagnostic defined in
# current_ld_mr.py. Large conditional_delta_std is an instability red flag.
ld_table=pd.read_csv(ROOT/'data/intermediate/current_ld_mr.tsv',sep='\t')
ld_table=ld_table[ld_table.gene=='IL4R'].copy()
ld_table.to_csv(out/'final_clumped_diagnostics.tsv',sep='\t',index=False)
print('CLUMPED_DIAGNOSTICS')
print(ld_table.to_string(index=False))


