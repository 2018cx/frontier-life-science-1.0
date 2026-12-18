import pandas as pd
inst=pd.read_csv('/app/data/GSE92742/GSE92742_Broad_LINCS_inst_info.txt.gz',sep='\t',low_memory=False)
for gene in ['GLS','Met','MET']:
 x=inst[inst.pert_iname.eq(gene)];print(gene,len(x));print(x.groupby(['pert_type','cell_id','pert_time']).size().to_string(),flush=True)
 print(x.head().to_string(index=False),flush=True)
cr=inst[inst.pert_iname.eq('crizotinib')];print('CRIZ',len(cr),cr.groupby(['cell_id','pert_dose','pert_time']).size().to_string(),flush=True)
