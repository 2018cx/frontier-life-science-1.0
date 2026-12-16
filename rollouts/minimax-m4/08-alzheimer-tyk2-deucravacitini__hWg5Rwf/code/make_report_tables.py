import pandas as pd,numpy as np
T='/app/analysis/tables'
# disease key rows
f=pd.read_csv(T+'/seaad_focused_contrasts.csv')
rows=[]
for cell in ['neuron','glia']:
 for region in ['MEC','MTG']:
  for score in ['IFN_alpha_hallmark','typeI_IFN_response_GOBP','TYK2_ISG_panel']:
   for model,term,label in [('additive_ADNC_LATE','LATE_pos','LATE stage 1-3 vs not identified'),('additive_ADNC_logpTDP','log_pTDP','local log1p(pTDP43 area)'),('group4_planned','AD_TDP+ minus AD_TDP-','AD TDP+ vs AD TDP-')]:
    x=f[(f.cell==cell)&(f.region==region)&(f.score==score)&(f.model==model)&(f.term==term)]
    if len(x):
     r=x.iloc[0];rows.append({'cell':cell,'region':region,'score':score,'contrast':label,'n':int(r.n),'coef':r.coef,'se':r.se,'p_HC3':r.p})
pd.DataFrame(rows).to_csv(T+'/report_disease_key_results.csv',index=False)
# drug key
c=pd.read_csv(T+'/chemical_identity_comparison.csv');c.to_csv(T+'/report_chemical_identity.csv',index=False)
r=pd.read_csv(T+'/pdb_contact_residues.csv');h=pd.read_csv(T+'/pdb_hbond_candidates.csv');s=pd.read_csv(T+'/pdb_ligand_sasa.csv');j=pd.read_csv(T+'/jak_pocket_structural_comparison.csv')
print(pd.DataFrame(rows).to_string(index=False));print('\ncontacts',r[r.pdb=='6NZP'].groupby('chain').size().to_dict(),'hb',h[h.pdb=='6NZP'].groupby('chain').size().to_dict());print(s[s.pdb=='6NZP'].to_string(index=False));print(j[j.alignment.isin(['all_common','pocket_contacts'])].to_string(index=False))
