import json, pathlib
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
from scipy.stats import spearmanr

BASE=pathlib.Path('/app/analysis/raw/pride/maxquant')
OUT=pathlib.Path('/app/analysis/results')
pg=pd.read_csv(BASE/'proteinGroups.txt',sep='\t',low_memory=False)
pep=pd.read_csv(BASE/'peptides.txt',sep='\t',low_memory=False)
sup=pd.read_csv('/app/analysis/raw/pride/Baricitinib_supplement_final.csv')
conditions=['3nM','10nM','30nM','100nM','300nM','1000nM','3000nM','30000nM']
doses_um=np.array([.003,.01,.03,.1,.3,1,3,30])
lfq_cols=[f'LFQ intensity {c}' for c in conditions]
row=pg.loc[pg['Gene names'].eq('AAK1')].iloc[0]
dmso=float(row['LFQ intensity DMSO'])
raw_lfq=row[lfq_cols].to_numpy(float)
relative=raw_lfq/dmso
sup_row=sup.loc[sup['Gene Name'].eq('AAK1')].iloc[0]
sup_relative=sup_row[[f'Relative Intensity {c[:-2]} nM' for c in conditions]].to_numpy(float)
max_abs_diff=float(np.max(np.abs(relative-sup_relative)))

def anchored_3pl(x,bottom,log_ec50,slope):
    return bottom+(1-bottom)/(1+(x/np.exp(log_ec50))**slope)
popt,pcov=curve_fit(anchored_3pl,doses_um,relative,p0=[.05,np.log(.08),1],bounds=([0,np.log(1e-5),.05],[1,np.log(1e3),8]),maxfev=200000)
pred=anchored_3pl(doses_um,*popt)
r2=1-np.sum((relative-pred)**2)/np.sum((relative-relative.mean())**2)

unique=pep.loc[pep['Proteins'].eq('Q2M2I8')].copy()
unique['in_kinase_domain']=(unique['Start position']<=315)&(unique['End position']>=46)
peptide_rows=[]
for _,peptide in unique.iterrows():
    dmso_int=float(peptide['Intensity DMSO'])
    record={
        'sequence':peptide['Sequence'],
        'start':int(peptide['Start position']),
        'end':int(peptide['End position']),
        'in_kinase_domain_46_315':bool(peptide['in_kinase_domain']),
        'DMSO_intensity':dmso_int,
    }
    for cond in conditions:
        value=float(peptide[f'Intensity {cond}'])
        record[f'{cond}_intensity']=value
        record[f'{cond}_relative']=value/dmso_int if dmso_int>0 else np.nan
    peptide_rows.append(record)
peptide_df=pd.DataFrame(peptide_rows)
peptide_df.to_csv(OUT/'aak1_peptide_intensities.csv',index=False)
detected=peptide_df.loc[peptide_df['DMSO_intensity']>0].copy()
peptide_summary={}
for cond in conditions:
    values=detected[f'{cond}_relative'].to_numpy(float)
    peptide_summary[cond]={
        'n_DMSO_detected_unique_peptides':int(len(detected)),
        'n_detected_at_dose':int((detected[f'{cond}_intensity']>0).sum()),
        'median_relative_intensity':float(np.median(values)),
        'fraction_below_half_DMSO':float(np.mean(values<0.5)),
        'kinase_domain_peptide_median_relative_intensity':float(np.median(detected.loc[detected['in_kinase_domain_46_315'],f'{cond}_relative'])),
        'kinase_domain_peptide_fraction_below_half_DMSO':float(np.mean(detected.loc[detected['in_kinase_domain_46_315'],f'{cond}_relative']<0.5)),
    }

# Data-derived flat protein controls from the same raw LFQ matrix.
norm=pg[lfq_cols].div(pg['LFQ intensity DMSO'],axis=0)
flat=(norm.max(axis=1)-norm.min(axis=1)<.35)&(norm.min(axis=1)>.7)&pg['LFQ intensity DMSO'].notna()
flat_3um=norm.loc[flat,'LFQ intensity 3000nM'].dropna().to_numpy(float)
metrics={
    'protein_accession':'Q2M2I8',
    'gene':'AAK1',
    'DMSO_LFQ_intensity':dmso,
    'raw_LFQ_intensity_by_condition':{c:float(v) for c,v in zip(conditions,raw_lfq)},
    'DMSO_normalized_LFQ_by_condition':{c:float(v) for c,v in zip(conditions,relative)},
    'percent_depletion_by_condition':{c:float((1-v)*100) for c,v in zip(conditions,relative)},
    'max_absolute_difference_from_supplement_CSV':max_abs_diff,
    'spearman_dose_vs_normalized_LFQ':{'rho':float(spearmanr(doses_um,relative).statistic),'p_value':float(spearmanr(doses_um,relative).pvalue)},
    'anchored_3pl_fit':{'bottom':float(popt[0]),'EC50_uM':float(np.exp(popt[1])),'slope':float(popt[2]),'R2':float(r2)},
    'AAK1_3uM_percentile_among_flat_raw_LFQ_controls':float((flat_3um<=relative[-2]).mean()*100),
    'flat_raw_LFQ_control_count':int(flat.sum()),
    'flat_raw_LFQ_control_3uM_median':float(np.median(flat_3um)),
    'flat_raw_LFQ_control_3uM_IQR':[float(np.percentile(flat_3um,25)),float(np.percentile(flat_3um,75))],
    'unique_AAK1_peptide_count':int(len(unique)),
    'DMSO_detected_unique_AAK1_peptide_count':int(len(detected)),
    'kinase_domain_unique_peptide_count':int(unique['in_kinase_domain'].sum()),
    'DMSO_detected_kinase_domain_peptide_count':int(detected['in_kinase_domain_46_315'].sum()),
    'peptide_level_summary':peptide_summary,
}
(OUT/'maxquant_aak1_analysis.json').write_text(json.dumps(metrics,indent=2)+'\n')
print(json.dumps(metrics,indent=2))
