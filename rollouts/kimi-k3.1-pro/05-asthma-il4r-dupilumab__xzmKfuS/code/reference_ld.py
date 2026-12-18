"""Regional 1000G phase1 EUR reference correlation with exact allelic matching."""
import pysam
import numpy as np
import pandas as pd
from pathlib import Path
ROOT=Path('/app')
VCF='https://ftp.1000genomes.ebi.ac.uk/vol1/'+'ftp/release/20110521/ALL.chr16.phase1_release_v3.20101123.snps_indels_svs.genotypes.vcf.gz'
OUT=ROOT/'data/intermediate/1000g_eur_ld.npz'
if not OUT.exists():
    panel=pd.read_csv(ROOT/'data/raw/1000g_panel.txt',sep='\t',header=None,usecols=[0,1,2],names=['sample','population','super_population'])
    wanted=set(panel.loc[panel.super_population=='EUR','sample'])
    vcf=pysam.VariantFile(VCF)
    vcf.subset_samples([s for s in vcf.header.samples if s in wanted])
    samples=list(vcf.header.samples)
    print('SAMPLES',len(samples),samples[:5],flush=True)
    columns=['variant','chrom','position','ref','alt','rsid']+samples
    temp=ROOT/'data/raw/1000g_regional_eur_parsed'
    with open(str(temp)+'.tsv','w') as target:
        target.write('\t'.join(columns)+'\n')
        for record in vcf.fetch('16',27_288_000,27_405_000):
            if len(record.alts)!=1 or len(record.ref)!=1 or len(record.alts[0])!=1:continue
            gt=[]
            for sample in vcf.header.samples:
                call=record.samples[sample].get('GT') or (None,None)
                gt.append(np.nan if None in call or len(call)<2 else call[0]+call[1])
            gt=np.array(gt,dtype=float)
            n_called=np.sum(np.isfinite(gt))
            if n_called<25:continue
            frequency=np.nansum(gt)/(2*n_called)
            if frequency==0 or frequency==1:continue
            key='chr16_'+str(record.pos)+'_'+record.ref+'_'+record.alts[0]
            values=[np.nan if call[0] is None else (2-call[0] if ph[0] else call[0]) for call,ph in zip(record.samples.get('GT') or {},record.samples.values('PL'))] if False else []
            # Exact reference-indexed genotype 0/1 dosage. Values are either missing or alt dosage.
            target.write('\t'.join([key,'16',str(record.pos),record.ref,record.alts[0],'NA' if record.id is None else record.id, *[str(x) for x in gt]])+'\n')
    full=pd.read_csv(str(temp)+'.tsv',sep='\t')
    positions=np.array(full['position'])
    matrix=full[samples].to_numpy(dtype=float)
    correlations=np.corrcoef(matrix)
    metadata=full[['variant','chrom','position','ref','alt','rsid']]
    namespace=dict(samples=np.asarray(samples),metadata=metadata.to_records(index=False),dosage=matrix,ld=correlations)
    np.savez_compressed(OUT,**namespace)
    print('COMPUTED',matrix.shape,correlations.shape,flush=True)
else:
    np.load(OUT)
    print('OUTPUT EXISTS')
