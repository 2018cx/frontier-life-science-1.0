"""Map STAR-Fusion breakpoints to canonical GENCODE v44 BCR/ABL1 transcripts (GRCh38)."""
import gzip, re
GTF="/app/analysis/data/uniprot/gencode.v44.basic.gtf.gz"
want={"ENSG00000186716":"BCR","ENSG00000097007":"ABL1"}
tx_exons={}; tx_gene={}; canonical=set(); gene_info={}
with gzip.open(GTF,"rt") as fh:
    for line in fh:
        if line.startswith("#"): continue
        c=line.rstrip("\n").split("\t")
        if len(c)<9: continue
        m=re.search(r'gene_id "([^"]+?)(?:\.\d+)?"',c[8]); gid=m.group(1)
        if gid not in want: continue
        mt=re.search(r'transcript_id "([^"]+?)(?:\.\d+)?"',c[8])
        if c[2]=="gene":
            gene_info[want[gid]]=(c[0],int(c[3]),int(c[4]),c[6])
        if not mt: continue
        tid=mt.group(1); tx_gene[tid]=want[gid]
        if "Ensembl_canonical" in c[8] or "MANE_Select" in c[8]: canonical.add(tid)
        if c[2]=="exon":
            tx_exons.setdefault(tid,[]).append((int(c[3]),int(c[4])))
chosen={}
for tid,g in tx_gene.items():
    if tid in canonical and g not in chosen: chosen[g]=tid
print("canonical transcripts:",chosen)
breaks={"ABL1":[130854064,130714455,130835525],
        "BCR":[23289621,23290413,23253799,23292541,23290339,23182239,23289517,23295024]}
for g,tid in chosen.items():
    ch,s,e,strand=gene_info[g]
    ex=sorted(tx_exons[tid])
    print(f"\n{g} {tid} {ch}:{s}-{e} ({strand}), {len(ex)} exons")
    for i,(a,b) in enumerate(ex,1): print(f"  exon {i:2d}: {a}-{b}")
    for bp in sorted(set(breaks[g])):
        inside=[i for i,(a,b) in enumerate(ex,1) if a<=bp<=b]
        if inside: pos=f"exon {inside[0]}"
        else:
            # intron = gap between exons (1-based intron number = upstream exon)
            intr=None
            for i in range(len(ex)-1):
                if ex[i][1]<bp<ex[i+1][0]: intr=i+1; break
            pos=f"intron {intr}" if intr else "outside transcript"
        print(f"  breakpoint {ch}:{bp} -> {pos}")
