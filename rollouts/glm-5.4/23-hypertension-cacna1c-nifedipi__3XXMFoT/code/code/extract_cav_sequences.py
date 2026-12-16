"""Rebuild human Cav alpha1-subunit protein sequences from the UCSC hg38 genome (BSgenome 2bit) + Ensembl 86 annotation (EnsDb sqlite)."""
import sqlite3, struct, numpy as np, json, pandas as pd
from Bio.Seq import Seq
LOG=open('/app/analysis/logs/sequence_summary.txt','w')
def P(*a):
    s=' '.join(str(x) for x in a); print(s); LOG.write(s+'\n')
TWOBIT='/app/data/derived/bioconductor/BSgenome.Hsapiens.UCSC.hg38/inst/extdata/single_sequences.2bit'
class TwoBit:
    def __init__(self,path):
        self.f=open(path,'rb'); sig,ver,n,res=struct.unpack('<IIII',self.f.read(16))
        assert sig==0x1A412743 and ver==0, (hex(sig),ver)
        self.index={}
        for _ in range(n):
            ln=self.f.read(1)[0]; name=self.f.read(ln).decode(); off=struct.unpack('<I',self.f.read(4))[0]; self.index[name]=off
        self.seqcount=n
    def seq(self,chrom,start,end):  # 0-based half-open, like python slicing
        if getattr(self,'_cache_chrom',None)!=chrom:
            off=self.index[chrom]; self.f.seek(off)
            size,nb=struct.unpack('<II',self.f.read(8))
            if nb: self.f.read(8*nb)
            mb=struct.unpack('<I',self.f.read(4))[0]
            if mb: self.f.read(8*mb)
            self.f.read(4)
            b=self.f.read((size+3)//4)
            arr=np.frombuffer(b,dtype=np.uint8)
            codes=np.empty(len(arr)*4,dtype=np.uint8)
            codes[0::4]=arr>>6; codes[1::4]=(arr>>4)&3; codes[2::4]=(arr>>2)&3; codes[3::4]=arr&3
            self._cache=(chrom,codes,size); self._cache_chrom=chrom
        chrom_,codes,size=self._cache
        sub=codes[start:min(end,size)]
        return ''.join('TCAG'[c] for c in sub)

tb=TwoBit(TWOBIT)
P('2bit sequences:',tb.seqcount, 'chr12 length check: first 30 bases of CACNA1C gene region printed below')
# sanity: a known hg38 coordinate -> use EnsDb v86 metadata to confirm GRCh38
c=sqlite3.connect('/app/data/derived/bioconductor/EnsDb.Hsapiens.v86/inst/extdata/EnsDb.Hsapiens.v86.sqlite')
P(pd.read_sql("select * from metadata where name in ('genome_build','ensembl_version')",c).to_string(index=False))
genes=['CACNA1C','CACNA1D','CACNA1S','CACNA1A','CACNA1B','CACNA1E','CACNA1F','CACNA1G','CACNA1H']
g=pd.read_sql("select gene_id,gene_name,seq_name,seq_strand,gene_seq_start,gene_seq_end from gene where gene_biotype='protein_coding'",c)
g['seq_name']=g.seq_name.replace({'X':'chrX','Y':'chrY'}); g['chrom']=g.seq_name.where(g.seq_name.str.startswith('chr'),'chr'+g.seq_name.astype(str))
out={}
for gn in genes:
    row=g[g.gene_name==gn].iloc[0]; gene_id=row.gene_id; chrom=row.chrom; strand=int(row.seq_strand)
    tx=pd.read_sql("select tx_id,tx_seq_start,tx_seq_end,tx_cds_seq_start,tx_cds_seq_end,tx_biotype from tx where gene_id=? and tx_cds_seq_start is not null",c,params=(gene_id,))
    ex=pd.read_sql("select t.tx_id,t.exon_id,t.exon_idx,e.exon_seq_start,e.exon_seq_end from tx2exon t join exon e on t.exon_id=e.exon_id where t.tx_id in (select tx_id from tx where gene_id=?)",c,params=(gene_id,))
    best=None
    for t in tx.itertuples():
        e=ex[ex.tx_id==t.tx_id].sort_values('exon_idx')
        # build transcript sequence in transcript order
        parts=[]
        for x in e.itertuples():
            parts.append(tb.seq(chrom,x.exon_seq_start-1,x.exon_seq_end))
        seq=''.join(parts)
        # map CDS genomic start/end into transcript coordinates
        lens=[x.exon_seq_end-x.exon_seq_start+1 for x in e.itertuples()]
        if strand==1:
            cum=np.cumsum([0]+lens)
            def gpos(p):
                for i,x in enumerate(e.itertuples()):
                    if x.exon_seq_start<=p<=x.exon_seq_end: return cum[i]+(p-x.exon_seq_start)
                return None
            s=gpos(t.tx_cds_seq_start); en=gpos(t.tx_cds_seq_end)  # inclusive end
            cds=seq[s:en+1]
        else:
            parts=[str(Seq(tb.seq(chrom,x.exon_seq_start-1,x.exon_seq_end)).reverse_complement()) for x in e.itertuples()]
            seq=''.join(parts)
            lens=[x.exon_seq_end-x.exon_seq_start+1 for x in e.itertuples()]
            cum=np.cumsum([0]+lens)
            def gpos(p):
                for i,x in enumerate(e.itertuples()):
                    if x.exon_seq_start<=p<=x.exon_seq_end: return cum[i]+(x.exon_seq_end-p)
            s=gpos(t.tx_cds_seq_end); en=gpos(t.tx_cds_seq_start)
            cds=seq[s:en+1]
        prot=str(Seq(cds).translate())
        aa=len(prot)-1 if prot.endswith('*') else len(prot)
        if best is None or aa>best[1]: best=(t.tx_id,aa,prot,cds,strand,chrom,t.tx_seq_start,t.tx_seq_end,e.exon_id.nunique(),internal:=prot[:-1].count('*'))
    txid,aa,prot,cds,strand,chrom,ts,te,nex,internal=best
    out[gn]=dict(tx_id=txid,length_aa=aa,internal_stops=internal,strand=strand,chrom=chrom,tx_start=int(ts),tx_end=int(te),n_exons=int(nex),protein=prot.rstrip('*'),cds_nt=len(cds))
    P(f'{gn}: {txid} len={aa} aa, internal stops={internal}, CDS nt={len(cds)}, exons={nex}, strand={strand}, {chrom}:{int(ts)}-{int(te)} (GRCh38)')
json.dump(out,open('/app/analysis/tables/cav_family_sequences.json','w'))
with open('/app/analysis/tables/cav_family_proteins.fasta','w') as fh:
    for gn,v in out.items(): fh.write(f'>{gn} {v["tx_id"]} {v["length_aa"]}aa\n{v["protein"]}\n')
