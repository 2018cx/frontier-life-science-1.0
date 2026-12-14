import json, math, sys
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices
sys.path.insert(0,"scripts")

AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G',
'HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T',
'TRP':'W','TYR':'Y','VAL':'V','MSE':'M'}

def fasta_seq(path):
    return str(next(SeqIO.parse(path,"fasta")).seq)

def pdb_chain(path, chain="A"):
    seq={}; coords={}
    for l in open(path):
        if l.startswith("ATOM") and l[21]==chain and l[12:16].strip()=="CA":
            res=l[17:20].strip(); num=int(l[22:26])
            if num in seq: continue
            seq[num]=AA3.get(res,"X")
            coords[num]=(float(l[30:38]),float(l[38:46]),float(l[46:54]))
    nums=sorted(seq); return "".join(seq[n] for n in nums), nums, coords

def align_maps(query, target, q_gap_positions=None):
    """Global align query vs target; return list of (q_idx,t_idx) matched pairs."""
    al=Align.PairwiseAligner(); al.mode="global"; al.open_gap_score=-10; al.extend_gap_score=-0.5
    a=al.align(query,target)[0]
    pairs=a.aligned  # arrays of (start,end)
    mapping={}
    for (qs,qe),(ts,te) in zip(pairs[0],pairs[1]):
        for k in range(qe-qs): mapping[qs+k]=ts+k
    identity=sum(query[q]==target[t] for q,t in mapping.items())/len(mapping)
    return mapping, identity, a

def ligand_residue_contacts(pdb, ligname, chain="A", cut=4.0, hb=3.5):
    lig=[]
    for l in open(pdb):
        if l.startswith("HETATM") and l[17:20].strip()==ligname and l[21]==chain and l[12:16].strip()[0]!="H":
            lig.append((l[76:78].strip() or l[12:16].strip()[0],
                        (float(l[30:38]),float(l[38:46]),float(l[46:54]))))
    contact={}; hbs=[]
    for l in open(pdb):
        if l.startswith("ATOM") and l[21]==chain:
            elem=(l[76:78].strip() or l[12:16].strip()[0])
            p=(float(l[30:38]),float(l[38:46]),float(l[46:54]))
            d=min(math.dist(p,q[1]) for q in lig)
            if d<=cut:
                num=int(l[22:26]); res=l[17:20].strip()
                if num not in contact or d<contact[num][1]: contact[num]=(res,round(d,2),elem)
                if d<=hb and elem in ("N","O"): hbs.append((num,res,round(d,2),elem))
    return contact, hbs

blosum=substitution_matrices.load("BLOSUM62")
def similar(a,b): return blosum.get((a,b), blosum.get((b,a), -999))>0

# sequences
aak1_full=fasta_seq("data/aak1.fasta"); bike_full=fasta_seq("data/bmp2k.fasta"); jak2_full=fasta_seq("data/jak2.fasta")
aak1_kd=aak1_full[45:315]; bike_kd=bike_full[50:316]; jak2_jh1=jak2_full[848:1124]

ab,id_ab,al_ab=align_maps(bike_kd, aak1_kd)   # bike idx -> aak1 idx
aj,id_aj,al_aj=align_maps(jak2_jh1, aak1_kd)
print(f"kinase domain identity: BMP2K(BIKE)-AAK1 {id_ab*100:.1f}%  | JAK2(JH1)-AAK1 {id_aj*100:.1f}%")

# PDB chains aligned to uniprot kinase domains
bike_pdb_seq, bike_nums, bike_coords = pdb_chain("data/pdb/4W9X.pdb")
jak_pdb_seq,  jak_nums,  jak_coords  = pdb_chain("data/pdb/6VN8.pdb")
aak_pdb_seq,  aak_nums,  aak_coords  = pdb_chain("data/pdb/4WSQ.pdb")
m_bike,_=align_maps(bike_pdb_seq, bike_kd)[:2]
m_jak ,_=align_maps(jak_pdb_seq, jak2_jh1)[:2]
m_aak ,_=align_maps(aak_pdb_seq, aak1_kd)[:2]
# maps: pdb-order idx -> domain idx ; build residue-number -> uniprot full position
bike_pdb2uni={n:51+m_bike[i] for i,n in enumerate(bike_nums) if i in m_bike}
jak_pdb2uni ={n:849+m_jak[i]  for i,n in enumerate(jak_nums)  if i in m_jak}
aak_pdb2uni ={n:46+m_aak[i]   for i,n in enumerate(aak_nums)  if i in m_aak}
aak_uni2pdb={v:k for k,v in aak_pdb2uni.items()}

# baricitinib contacts in BIKE (4W9X) and JAK2 (6VN8)
bike_contact,bike_hb=ligand_residue_contacts("data/pdb/4W9X.pdb","3JW")
jak_contact,jak_hb=ligand_residue_contacts("data/pdb/6VN8.pdb","3JW")
print("\n4W9X baricitinib H-bond residues (BIKE):", bike_hb)
print("6VN8 baricitinib H-bond residues (JAK2):", jak_hb)

rows=[]
for num,(res,d,elem) in sorted(bike_contact.items()):
    if num not in bike_pdb2uni: continue
    bike_uni=bike_pdb2uni[num]; bike_dom=bike_uni-51
    if bike_dom not in ab: continue
    aak_dom=ab[bike_dom]; aak_uni=aak_dom+46
    aak_resn=aak1_full[aak_uni-1]; bike_resn=bike_full[bike_uni-1]
    pdbnum=aak_uni2pdb.get(aak_uni)
    rows.append(["BIKE",num,res,bike_uni,bike_resn,aak_uni,pdbnum,aak_resn,
                 "identical" if bike_resn==aak_resn else ("similar" if similar(bike_resn,aak_resn) else "different"), d])
import pandas as pd
df=pd.DataFrame(rows,columns=["source","pdb_res","pdb_aa","uniprot_pos","bike_aa","AAK1_uniprot","AAK1_pdb","AAK1_aa","relation","dist_A"])
df.to_csv("results/bike_baricitinib_contacts_to_aak1.tsv",sep="\t",index=False)
print("\nBIKE baricitinib 4A contacts mapped to AAK1:")
print(df.to_string(index=False))
n_id=(df.relation=="identical").sum(); n_sim=(df.relation=="similar").sum()
print(f"\nAAK1 pocket conservation at BIKE-baricitinib contact sites: {n_id} identical + {n_sim} similar of {len(df)}")

# JAK2 transfer (context)
rows2=[]
for num,(res,d,elem) in sorted(jak_contact.items()):
    if num not in jak_pdb2uni: continue
    ju=jak_pdb2uni[num]; jd=ju-849
    if jd not in aj: continue
    ad=aj[jd]; au=ad+46
    rows2.append([num,res,ju,jak2_full[ju-1],au,aak1_full[au-1],
                  "identical" if jak2_full[ju-1]==aak1_full[au-1] else ("similar" if similar(jak2_full[ju-1],aak1_full[au-1]) else "different"),d])
df2=pd.DataFrame(rows2,columns=["JAK2_pdb","JAK2_aa","JAK2_uni","jk_aa","AAK1_uni","AAK1_aa","relation","dist_A"])
df2.to_csv("results/jak2_baricitinib_contacts_to_aak1.tsv",sep="\t",index=False)
print("\nJAK2 baricitinib 4A contacts mapped to AAK1:")
print(df2.to_string(index=False))
n2=(df2.relation=="identical").sum(); s2=(df2.relation=="similar").sum()
print(f"AAK1 conservation at JAK2-baricitinib contact sites: {n2} identical + {s2} similar of {len(df2)}")
