import sys, json, time; sys.path.insert(0,'/app/analysis')
import numpy as np, fusion_scan as F
b,a,refs=F.build_index()
# region-specific indexes
abl=refs["ABL1_1b"]; bcr=refs["BCR"]
def kmer_set(seq):
    return np.unique(F.hashes_from_seqs([seq[i:i+20] for i in range(len(seq)-19)]).ravel())
import json as J
meta=J.load(open("/app/analysis/ABL1_1b.json"))
ex=meta["exon_seqs"]
regions={"ABL1_exon1":kmer_set(ex[0]),"ABL1_exon2_a2":kmer_set(ex[1]),"ABL1_kinase":kmer_set(ex[3]),"ABL1_3UTR":kmer_set(ex[-1][-1500:])}
bm=J.load(open("/app/analysis/BCR_ensembl_canonical.json"))
pos=0; bex=[]
for (s,e,i) in bm["exons"]:
    L=e-s+1; bex.append(bcr[pos:pos+L]); pos+=L
regions["BCR_exon1"]=kmer_set(bex[0]); regions["BCR_exon13"]=kmer_set(bex[12]); regions["BCR_exon14"]=kmer_set(bex[13])
samples={"SRR10446444":"BM1","SRR10446445":"BM2","SRR10446446":"BM3","SRR10446447":"BM4",
         "SRR10446448":"CP1","SRR10446449":"CP2","SRR10446450":"CP3"}
out={}
for acc,name in samples.items():
    tot={"n_reads":0}; reg={k:0 for k in regions}; chim=[]; bcr_only=0; abl_only=0
    for mate in (1,2):
        p=f"/app/analysis/reads/{acc}_{mate}.fastq.gz"
        for batch in F.iter_fastq(p):
            L=len(batch[0]); keep=[r for r in batch if len(r)==L]
            if not keep: continue
            tot["n_reads"]+=len(keep)
            H=F.hashes_from_seqs(keep); Hr=F.hashes_from_seqs([F.revcomp(r) for r in keep])
            mb=np.maximum(np.isin(H,b).sum(1),np.isin(Hr,b).sum(1))
            ma=np.maximum(np.isin(H,a).sum(1),np.isin(Hr,a).sum(1))
            bcr_only+=int(((mb>=8)&(ma==0)).sum()); abl_only+=int(((ma>=8)&(mb==0)).sum())
            for k,v in regions.items():
                reg[k]+=int(((np.isin(H,v).sum(1)>=8)|(np.isin(Hr,v).sum(1)>=8)).sum())
            idx=np.where((mb>=5)&(ma>=5))[0]
            for i in idx:
                chim.append({"mate":mate,"seq":keep[i],"mb":int(mb[i]),"ma":int(ma[i])})
    out[name]={"acc":acc,"n_reads":tot["n_reads"],"bcr_only":bcr_only,"abl_only":abl_only,"regions":reg,"n_chimeric":len(chim),"chim":chim}
    print(name,tot["n_reads"],"BCR",bcr_only,"ABL1",abl_only,"chim",len(chim),{k:reg[k] for k in regions},flush=True)
json.dump(out,open("/app/analysis/full_scan.json","w"))
