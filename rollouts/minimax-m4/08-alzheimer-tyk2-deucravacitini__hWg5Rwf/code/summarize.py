import json,pandas as pd,numpy as np,os
T='/app/analysis/tables';out={}
m=pd.read_csv('/app/data/derived/seaad/metadata.csv')
out['seaad']={'donors':int(m['Donor ID'].nunique()),'samples':len(m),'MEC_samples':int((m['Brain Region']=='MEC').sum()),'MTG_samples':int((m['Brain Region']=='MTG').sum()),'MEC_donors':int(m[m['Brain Region']=='MEC']['Donor ID'].nunique()),'MTG_donors':int(m[m['Brain Region']=='MTG']['Donor ID'].nunique()),'paired_donors':len(set(m[m['Brain Region']=='MEC']['Donor ID'])&set(m[m['Brain Region']=='MTG']['Donor ID'])),'pTDP_available':m.groupby('Brain Region')['pTDP43_pct'].apply(lambda s:int(s.notna().sum())).to_dict(),'group_counts':m.groupby(['Brain Region','group4']).size().to_dict()}
# convert tuple keys
out['seaad']['group_counts']={f'{k[0]}|{k[1]}':int(v) for k,v in out['seaad']['group_counts'].items()}
for name,p in [('neuron',T+'/seaad_pathway_audit.json'),('glia',T+'/glia/seaad_glia_pathway_audit.json')]:
 d=json.load(open(p));out[name+'_genes']={'total':d['n_genes_total'],'filtered':d['n_genes_filtered'],'sets':{k:{'defined':v['n_defined'],'present':v['n_present']} for k,v in d['set_info'].items()}}
# key model rows
f=pd.read_csv(T+'/seaad_focused_contrasts.csv');out['key_models']=f[(f.model.isin(['additive_ADNC_LATE','additive_ADNC_logpTDP','group4_planned'])) & (f.score.isin(['IFN_alpha_hallmark','typeI_IFN_response_GOBP','TYK2_ISG_panel'])) & (f.term.isin(['LATE_pos','log_pTDP','AD_TDP+ minus AD_TDP-']))][['cell','region','score','model','term','n','coef','se','p']].to_dict('records')
out['interaction']=pd.read_csv(T+'/seaad_interaction_tests.csv').to_dict('records')
out['loo']=pd.read_csv(T+'/seaad_leave_one_out.csv').to_dict('records')
out['gene_set_perm']=pd.read_csv(T+'/seaad_geneset_permutation.csv').to_dict('records')
out['direct_ptdp']=pd.read_csv(T+'/seaad_direct_ptdp_models.csv').to_dict('records')
out['restricted_direct']=pd.read_csv(T+'/seaad_restricted_direct_models.csv').to_dict('records')
json.dump(out,open(T+'/summary.json','w'),indent=1,default=lambda o:o.item() if hasattr(o,'item') else str(o));print(json.dumps(out['seaad'],indent=1));print('key models',len(out['key_models']))
