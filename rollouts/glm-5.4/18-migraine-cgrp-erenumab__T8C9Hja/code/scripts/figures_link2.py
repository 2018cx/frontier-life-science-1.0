import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":8})
T=pd.read_csv("/app/analysis/tables/link2_6UMG_contacts.csv"); T=T[T["copy"]=="copy1"]
fig,ax=plt.subplots(1,2,figsize=(10,4.6),gridspec_kw={"width_ratios":[1.3,1]})
# contact map: Fab residue vs receptor residue
for ch,col in (("CALCRL","#1f77b4"),("RAMP1","#2ca02c")):
    for fc,mk in (("H","o"),("L","s")):
        d=T[(T.receptor==ch)&(T.fab_chain==fc)]
        ax[0].scatter(d.rec_resnum,d.fab_resnum,s=22*(4.6-d.min_dist).clip(.3),c=col,marker=mk,label=f"{ch} contacts, Fab {fc}",alpha=.8)
# CDR bands on the y axis
for k in ("H1","H2","H3","L1","L2","L3"):
    d=T[T.cdr.astype(str).str.contains(k)]
    if len(d): ax[0].axhspan(d.fab_resnum.min()-.5,d.fab_resnum.max()+.5,color="#fdd" if k[0]=="H" else "#ddf",alpha=.6,zorder=0)
ax[0].set_ylim(20,120); ax[0].set_xlabel("receptor residue (UniProt numbering; CALCRL 21-133, RAMP1 70-85 shown)"); ax[0].set_ylabel("erenumab Fab residue (VH 26-115 / VL 31-95)")
ax[0].legend(fontsize=6,loc="upper left"); ax[0].set_title("6UMG: erenumab Fab - CGRP receptor ECD contacts (<4.5 A heavy atoms)\npink = VH CDRs, blue = VL CDRs",fontsize=8)
# footprint overlap bars
# numbers parsed from the footprint_overlap.txt output (cutoff 4.5 A) so that the figure cannot drift from the log
lines=open("/app/analysis/tables/footprint_overlap.txt").read().splitlines()
vals={}; st=None; cut=None
for i,l in enumerate(lines):
    if l.startswith("### "): st=l.split()[1]; cut=l.split()[3]
    if "(UniProt numbering" in l and cut=="4.5":
        rec=l.split()[0]; cg=[int(x) for x in lines[i+1].split(":")[1].split()]; er=set(int(x) for x in lines[i+2].split(":")[1].split())
        ecd=[x for x in cg if x<=140]; vals[(st,rec)]=(len(ecd),len([x for x in ecd if x in er]))
print(vals)
ant={"CALCRL":(11,11),"RAMP1":(5,0)}   # from link2_contacts_table.py output (3N7S antagonist footprint vs erenumab epitope)
lab=["CGRP on CALCRL ECD\n(7KNU, cryo-EM)","CGRP on CALCRL ECD\n(6E3Y, cryo-EM)","CGRP on RAMP1\n(7KNU)","CGRP on RAMP1\n(6E3Y)","Antagonist 3N7S\non CALCRL","Antagonist 3N7S\non RAMP1"]
tot=[vals[("7KNU.cif","CALCRL")][0],vals[("6E3Y.cif","CALCRL")][0],vals[("7KNU.cif","RAMP1")][0],vals[("6E3Y.cif","RAMP1")][0],ant["CALCRL"][0],ant["RAMP1"][0]]
sh=[vals[("7KNU.cif","CALCRL")][1],vals[("6E3Y.cif","CALCRL")][1],vals[("7KNU.cif","RAMP1")][1],vals[("6E3Y.cif","RAMP1")][1],ant["CALCRL"][1],ant["RAMP1"][1]]
print(list(zip(lab,tot,sh)))
y=np.arange(len(lab)); ax[1].barh(y,tot,color="#cccccc",label="residues contacted by CGRP / antagonist"); ax[1].barh(y,sh,color="#d62728",label="...also contacted by erenumab")
for i,(a,b) in enumerate(zip(tot,sh)): ax[1].text(a+.2,i,f"{b}/{a}",va="center",fontsize=7)
ax[1].set_yticks(y); ax[1].set_yticklabels(lab,fontsize=7); ax[1].invert_yaxis(); ax[1].set_xlabel("ECD residues within 4.5 A of ligand"); ax[1].legend(fontsize=6,loc="lower right"); ax[1].set_title("Overlap of ligand footprints with the erenumab epitope",fontsize=8)
plt.tight_layout(); plt.savefig("/app/analysis/figures/link2_erenumab_interface.png",dpi=130); print("ok")
