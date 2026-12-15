import json
from anarci import anarci
seqs=json.load(open('chain_seqs.json'))
detail=json.load(open('interface_detail.json'))
contacts={(c,p) for c,p in detail['r1']['ab_positions']}
result={}
for chain,marker in (('H','ASTKGP'),('L','RTVAAP')):
    full=seqs[chain]; var=full[:full.find(marker)]
    numbering,details,hits=anarci([(chain,var)],scheme='kabat',assign_germline=True)
    numbered,qs,qe=numbering[0][0]; info=details[0][0]
    seq2kabat={qs+1+i:num for i,(num,aa) in enumerate(numbered)}
    vg=info['germlines']['v_gene'][0][1]; jg=info['germlines']['j_gene'][0][1]
    result[chain]={'v_gene':vg,'j_gene':jg,'var_len':len(var)}
    print(f"chain {chain}: V={vg} J={jg} variable residues={len(var)}")
    if chain=='H': ranges={'CDR-H1':(31,35),'CDR-H2':(50,65),'CDR-H3':(95,102)}
    else: ranges={'CDR-L1':(24,34),'CDR-L2':(50,56),'CDR-L3':(89,97)}
    for cname,(lo,hi) in ranges.items():
        members=[(qs+1+i,num,aa) for i,(num,aa) in enumerate(numbered) if lo<=num[0]<=hi]
        print(" ",cname,"".join(a for _,_,a in members),[n for _,n,_ in members])
    print("  contact label-seq positions -> Kabat:")
    for pos in sorted(p for (c,p) in contacts if c==chain):
        print("   ",pos,full[pos-1],"->",seq2kabat.get(pos))
    result[chain]['seq2kabat']={str(k):list(v) for k,v in seq2kabat.items()}
json.dump(result,open('anarci_numbering.json','w'),indent=1)
