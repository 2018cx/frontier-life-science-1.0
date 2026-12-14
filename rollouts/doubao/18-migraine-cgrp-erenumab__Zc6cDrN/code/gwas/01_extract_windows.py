import gzip, json, math, sys
import pandas as pd, numpy as np
RAW='/app/data/raw'
OUT='/app/analysis/gwas'
WINDOWS={
 'CALCA_CALCB':('11',14904997-250000,15083701+250000),
 'CALCRL':('2',187341946-250000,187448506+250000),
 'RAMP1':('2',237858893-250000,237923438+250000),
 'RAMP2':('17',42758447-250000,42763537+250000),
 'RAMP3':('7',45157648-250000,45208133+250000),
 'HTR1F':('3',87792548-250000,87993839+250000),
 'TRPM8':('2',233917373-250000,234019522+250000),
}
def stream_finngen(path):
    with gzip.open(path,'rt') as f:
        hdr=f.readline().lstrip('#').strip().split('\t')
        for chunk in pd.read_csv(f,sep='\t',header=None,names=hdr,chunksize=500000,dtype={'chrom':str}):
            yield chunk
def stream_ukb(path):
    with gzip.open(path,'rt') as f:
        for chunk in pd.read_csv(f,sep='\t',chunksize=500000,dtype={'chromosome':str}):
            yield chunk
def extract_finngen():
    pieces=[]
    for ch in stream_finngen(f'{RAW}/finngen_R12_G6_MIGRAINE.gz'):
        for name,(c,lo,hi) in WINDOWS.items():
            m=ch[(ch.chrom==c)&(ch.pos>=lo)&(ch.pos<=hi)].copy()
            if len(m): m['locus']=name; pieces.append(m)
    df=pd.concat(pieces,ignore_index=True)
    df.to_csv(f'{OUT}/finngen_windows.tsv',sep='\t',index=False)
    return df
def extract_ukb():
    pieces=[]
    for ch in stream_ukb(f'{RAW}/GCST90671940.h.tsv.gz'):
        for name,(c,lo,hi) in WINDOWS.items():
            m=ch[(ch.chromosome==c)&(ch.base_pair_location>=lo)&(ch.base_pair_location<=hi)].copy()
            if len(m): m['locus']=name; pieces.append(m)
    df=pd.concat(pieces,ignore_index=True)
    df.to_csv(f'{OUT}/ukb_windows.tsv',sep='\t',index=False)
    return df
if __name__=='__main__':
    which=sys.argv[1]
    df=extract_finngen() if which=='fg' else extract_ukb()
    print(df.groupby('locus').size())
    print('total rows',len(df))
