"""Raw, donor-matched GSE19182 differentiated airway epithelial-cell contrasts.

The CEL binary layout follows Bioconductor affyio's read_binarycel_file_intensities:
intensity, standard deviation and pixel count are interleaved per cell. Only
platform-annotated probe IDs are selected, so unannotated high-intensity controls
are discarded. Quantile normalization is over platform-annotated probes.
"""
from pathlib import Path
import gzip
import io
import struct
import numpy as np
import pandas as pd
from scipy import stats

ROOT=Path('/app')
RAW=ROOT/'data/raw/gse19182'


def read_cel(path):
    with gzip.open(path,'rb') as handle:
        data=handle.read()
    magic,version,rows,cols,cells,header_length=struct.unpack('<6i',data[:24])
    assert magic==64 and version==4 and rows*cols==cells
    pos=24+header_length
    for field in [0,1]:
        length=struct.unpack_from('<i',data,pos)[0]
        pos+=4+length
    margin,outliers,masks,subgrids=struct.unpack_from('<4i',data,pos)
    pos+=16
    layout=np.dtype([('intensity','<f4'),('stdev','<f4'),('pixels','<i2')])
    values=np.frombuffer(data,layout,count=cells,offset=pos)['intensity']
    assert len(values)==cells and np.all(np.isfinite(values))
    assert np.all((values>=0)&(values<=65536))
    return values


def annotation():
    with gzip.open(ROOT/'data/raw/GPL6244.annot.gz','rt') as file:
        rows=[line for line in file if line.startswith('ID\t') or line[0].isdigit()]
    rows=[line for line in rows if line.startswith('ID\t') or line.split('\t',1)[0].isdigit()]
    frame=pd.read_csv(io.StringIO(''.join(rows)),sep='\t',dtype=str,
                      usecols=['ID','Gene symbol'])
    frame.ID=frame.ID.astype(int)
    return frame.drop_duplicates('ID').sort_values('ID')


def get_array(accession,name):
    path=RAW/f'{accession}_{name}.CEL.gz'
    assert path.exists(), f'download {path}'
    if path.stat().st_size<1_000_000:
        partial=RAW/f'{accession}_{name}.CEL.partial'
        if partial.exists(): partial.replace(path)
    assert path.stat().st_size>1_000_000,path
    return read_cel(path)


def main():
    if __import__('sys').argv[1:]==['--fetch']:
        import fetch_airway
        fetch_airway.fetch_all()
    ann=annotation()
    indices=ann.ID.to_numpy()
    assert np.all((indices>=0)&(indices<1102500))
    arrays=[]
    with gzip.open(ROOT/'data/raw/GSE19182_family.soft.gz','rt') as file:
        titles=[x.split('=',1)[1].strip() for x in file if x.startswith('!Sample_title')]
    assert len(titles)==21
    for i,name in enumerate(titles):
        accession=f'GSM{475535+i}'
        values=get_array(accession,name)[indices]
        number,donor,treatment=name.split('-')
        arrays.append((donor,treatment,values))
        print('ARRAY',name,'n probes',len(values),'raw median',float(np.median(values)),flush=True)
    assert len(titles)==len(arrays)
    raw=np.array([x[2] for x in arrays])
    log=np.log2(raw)
    mean_rank=np.sort(log,axis=0).mean(axis=0)
    for i in range(len(log)):
        order=np.argsort(log[i])
        log[i,order]=mean_rank
    normalized={f'{donor}_{condition}':values for (donor,condition,_),values in zip(arrays,log)}
    print('CONDITIONS',sorted(set((x[0],x[1]) for x in arrays)),flush=True)
    donors=['D24','D25','D26']
    probes=pd.DataFrame({'ID':ann.ID,'Gene symbol':ann['Gene symbol']})
    contrasts={}
    for donor in donors:
        for condition in ['IL4','IL13']:
            contrasts[f'{donor}_{condition}']=normalized[f'{donor}_{condition}']-normalized[f'{donor}_C']
    for donor in ['D21','D24','D25']:
        for condition in ['IFNalpha','IFNbeta','IFNgamma']:
            contrasts[f'{donor}_{condition}']=normalized[f'{donor}_{condition}']-normalized[f'{donor}_C']
    effects=pd.DataFrame(contrasts)
    output=pd.concat([probes,effects],axis=1)
    for condition in ['IL4','IL13','IFNalpha','IFNbeta','IFNgamma']:
        columns=[c for c in effects if c.endswith(condition)]
        output[f'response_{condition}']=effects[columns].mean(axis=1)
        tstat,p=stats.ttest_1samp(effects[columns].to_numpy(),0,axis=1)
        output[f'{condition}_mean_responder_delta_SE']=effects[columns].std(axis=1,ddof=1)/np.sqrt(len(columns))
    for first,second in [('IL4','IL13'),('IL4','IFNalpha'),('IL13','IFNalpha')]:
        a=output[f'response_{first}'];b=output[f'response_{second}']
        print('CONTRAST_SIMILARITY',first,second,'pearson',stats.pearsonr(a,b),
              'spearman',stats.spearmanr(a,b),flush=True)
    output.to_csv(ROOT/'data/intermediate/gse19182_probe_deltas.tsv',sep='\t',index=False)
    multi=output['Gene symbol'].fillna('').str.split('///').explode()
    # One mean per probe supports no marker-selection bias; a gene containing
    # multiple platform IDs is collapsed regardless of its response sign.
    response_columns=[c for c in output if c.startswith('response_') or c.endswith('_SE')]
    multi=multi.to_frame().join(output[response_columns],on=None)
    # previous join's pandas index alignment is invoked directly on the exploded frame
    multi=output.assign(**{'Gene symbol':output['Gene symbol'].fillna('').str.split('///')}).explode('Gene symbol')
    gene=multi.groupby('Gene symbol')[response_columns].mean()
    gene.to_csv(ROOT/'analysis/tables/gse19182_gene_effects.tsv',sep='\t')
    for symbol in ['STAT6','STAT1','STAT2','IRF9','IL4R','CCL26','CCL17']:
        if symbol in gene.index:
            print('GENE_DELTA',symbol,gene.loc[symbol,response_columns].to_string(),flush=True)
    # Donor-matched response concordance for a *predeclared, nonselected positive control*.
    if {'STAT1','STAT2','IRF9','STAT6'} <= set(gene.index):
        for symbol in ['STAT1','STAT2','IRF9','STAT6']:
            print('POSITIVE_CONTROLS',symbol,[f'{k}={v:.5g}' for k,v in gene.loc[symbol,[c for c in response_columns if c.startswith('response')]].items()],flush=True)


if __name__=='__main__': main()
