import pathlib,json,gzip,csv,math,sys
import numpy as np,pandas as pd
from array import array
ROOT=pathlib.Path('/app/data'); OUT=pathlib.Path('/app/analysis'); GW=ROOT/'gwas'
gene=json.load(open(ROOT/'ensembl_CACNA1C_grch37.json'))
GENE_START,GENE_END=gene['start'],gene['end']; PAD=500000
REGION_START,REGION_END=GENE_START-PAD,GENE_END+PAD
print('REGION',GENE_START,GENE_END,REGION_START,REGION_END,flush=True)

configs={
 'EUR_SBP':{'file':'GCST006624_SBP.txt.gz','kind':'evangelou','trait':'SBP','ancestry':'European'},
 'EUR_DBP':{'file':'GCST006630_DBP.txt.gz','kind':'evangelou','trait':'DBP','ancestry':'European'},
 'EAS_SBP':{'file':'GCST90018752_EAS_SBP.txt.gz','kind':'eas','trait':'SBP','ancestry':'East Asian'},
 'EUR_HTN':{'file':'GCST90000060_HTN.txt','kind':'htn','trait':'Hypertension','ancestry':'European/multi-ancestry meta-analysis'},
}

def normalize_frame(df,kind):
    if kind=='evangelou':
        parts=df['MarkerName'].str.split(':',expand=True)
        out=pd.DataFrame({'chrom':parts[0].astype(str),'pos':pd.to_numeric(parts[1],errors='coerce'),
          'effect_allele':df['Allele1'].str.upper(),'other_allele':df['Allele2'].str.upper(),
          'maf':pd.to_numeric(df['Freq1'],errors='coerce'),'beta':pd.to_numeric(df['Effect'],errors='coerce'),
          'se':pd.to_numeric(df['StdErr'],errors='coerce'),'p':pd.to_numeric(df['P'],errors='coerce'),
          'rsid':df['MarkerName'],'n':pd.to_numeric(df['TotalSampleSize'],errors='coerce')})
    elif kind=='eas':
        out=pd.DataFrame({'chrom':df['chromosome'].astype(str),'pos':pd.to_numeric(df['base_pair_location'],errors='coerce'),
          'effect_allele':df['effect_allele'].str.upper(),'other_allele':df['other_allele'].str.upper(),
          'maf':pd.to_numeric(df['effect_allele_frequency'],errors='coerce'),'beta':pd.to_numeric(df['beta'],errors='coerce'),
          'se':pd.to_numeric(df['standard_error'],errors='coerce'),'p':pd.to_numeric(df['p_value'],errors='coerce'),
          'rsid':df['variant_id'].where(df['variant_id'].notna() & (df['variant_id']!='NA'),None),'n':np.nan})
    else:
        parts=df['MarkerName'].str.split(':',expand=True)
        out=pd.DataFrame({'chrom':parts[0].astype(str),'pos':pd.to_numeric(parts[1],errors='coerce'),
          'effect_allele':df['Allele1'].str.upper(),'other_allele':df['Allele2'].str.upper(),
          'maf':pd.to_numeric(df['Freq1'],errors='coerce'),'beta':np.nan,
          'se':1/df['Zscore'].abs().replace(0,np.nan),'p':pd.to_numeric(df['P-value'],errors='coerce'),
          'rsid':df['rsID'],'n':pd.to_numeric(df['N'],errors='coerce'),'z':pd.to_numeric(df['Zscore'],errors='coerce')})
    out['z']=out['beta']/out['se'] if 'z' not in out else out['z']
    return out

def process(name,cfg):
    path=GW/cfg['file']; print('\nPROCESS',name,path,flush=True)
    opener=gzip.open if path.suffix=='.gz' else open
    chi=array('d'); total=0; genome_sig=0; region_parts=[]; gene_parts=[]
    with opener(path,'rt') as f:
      for chunk in pd.read_csv(f,sep=(r'\s+' if cfg['kind']=='evangelou' else '\t'),chunksize=500000,low_memory=False):
        total+=len(chunk); df=normalize_frame(chunk,cfg['kind'])
        valid=df['p'].notna() & (df['p']>0) & (df['p']<=1)
        chi.extend(array('d',(pd.to_numeric(df.loc[valid,'p'],errors='coerce').to_numpy()**-1).tolist()))
        # Convert p to chi-square exactly via scipy after the streaming pass below if needed.
        genome_sig+=int((df['p']<5e-8).sum())
        reg=df[(df['chrom']=='12') & df['pos'].between(REGION_START,REGION_END)].copy(); region_parts.append(reg)
        gen=df[(df['chrom']=='12') & df['pos'].between(GENE_START,GENE_END)].copy(); gene_parts.append(gen)
    reg=pd.concat(region_parts,ignore_index=True).sort_values('p'); gen=pd.concat(gene_parts,ignore_index=True).sort_values('p')
    reg.to_csv(OUT/f'{name}_region.tsv',sep='\t',index=False); gen.to_csv(OUT/f'{name}_gene.tsv',sep='\t',index=False)
    from scipy.stats import chi2
    # Recompute genomic-control chi-square from the stored inverse p values without another file pass.
    p_equiv=1/np.frombuffer(chi,dtype=np.float64)
    lam=float(np.median(chi2.isf(p_equiv,1))/chi2.ppf(0.5,1))
    lead=reg.iloc[0].to_dict(); glead=gen.iloc[0].to_dict() if len(gen) else None
    for x in [lead,glead]:
      if x:
       for k,v in list(x.items()):
        if isinstance(v,(np.integer,)): x[k]=int(v)
        elif isinstance(v,(np.floating,)): x[k]=float(v) if pd.notna(v) else None
        elif pd.isna(v): x[k]=None
    r2=None
    if pd.notna(lead.get('beta')) and pd.notna(lead.get('maf')) and 0<lead['maf']<1:
      r2=float(2*lead['maf']*(1-lead['maf'])*lead['beta']**2)
    summary={'dataset':name,'file':str(path),'trait':cfg['trait'],'ancestry':cfg['ancestry'],
      'gene_grch37':[GENE_START,GENE_END],'analysis_region_grch37':[REGION_START,REGION_END],
      'total_variants':total,'genome_wide_p_lt_5e8':genome_sig,'genomic_control_lambda':lam,
      'region_variants':len(reg),'gene_variants':len(gen),'region_bonferroni_0_05':0.05/max(len(reg),1),
      'gene_bonferroni_0_05':0.05/max(len(gen),1),'lead_region':lead,'lead_gene':glead,
      'lead_single_snp_approx_variance_component':r2,'region_top20':json.loads(reg.head(20).to_json(orient='records'))}
    json.dump(summary,open(OUT/f'{name}_summary.json','w'),indent=2)
    print('SUMMARY',json.dumps({k:v for k,v in summary.items() if k!='region_top20'},indent=2),flush=True)
    print('TOP20\n',reg.head(20).to_string(index=False),flush=True)
    return summary

results={}
for name,cfg in configs.items():
    if len(sys.argv)>1 and name not in sys.argv[1:]: continue
    path=GW/cfg['file']
    if not path.exists(): print('MISSING',path); continue
    try: results[name]=process(name,cfg)
    except Exception as e: print('FAILED',name,type(e).__name__,e,flush=True)
json.dump(results,open(OUT/'gwas_summary_all.json','w'),indent=2)
