import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
OUT="/app/analysis/figures"; import os; os.makedirs(OUT, exist_ok=True)

# --- Fig 1: GTEx median TPM
g=json.load(open("/app/analysis/out/gtex_median_tpm.json"))
t2=pd.Series(g["SLC5A2"]).sort_values(ascending=True)
t1=pd.Series(g["SLC5A1"])
fig,ax=plt.subplots(1,2,figsize=(11,8))
ax[0].barh(range(len(t2)), t2.values, color="#c0392b")
ax[0].set_yticks(range(len(t2))); ax[0].set_yticklabels(t2.index, fontsize=7)
ax[0].set_xscale("symlog", linthresh=0.1); ax[0].set_xlabel("median TPM (GTEx v8)")
ax[0].set_title("SLC5A2 (SGLT2): kidney-restricted")
top=t2.index[-8:]
ax[1].barh(range(len(top)), t2[top].values, color="#c0392b", label="SLC5A2")
ax[1].barh(range(len(top)), t1[top].values, color="#2980b9", alpha=0.6, label="SLC5A1")
ax[1].set_yticks(range(len(top))); ax[1].set_yticklabels(top, fontsize=8)
ax[1].set_xscale("symlog", linthresh=0.1); ax[1].set_xlabel("median TPM"); ax[1].legend(); ax[1].set_title("top SLC5A2 tissues vs SLC5A1")
plt.tight_layout(); plt.savefig(f"{OUT}/fig1_gtex_expression.png", dpi=140); plt.close()

# --- Fig 2: GWAS cis-window + empirical null
fig,ax=plt.subplots(1,3,figsize=(14,4))
w=pd.read_csv("/app/analysis/data/GCST90475983_SLC5A2_cis_parsed.tsv", sep="\t")
ax[0].scatter(w["base_pair_location"]/1e6, -np.log10(w["p_value"]), s=6, c="#7f8c8d")
ax[0].axhline(-np.log10(5e-8), color="red", ls="--", lw=1)
ax[0].axvspan(31.483,31.491, color="orange", alpha=0.5, label="SLC5A2 gene")
ax[0].set_xlabel("chr16 position (Mb, GRCh38)"); ax[0].set_ylabel("-log10 p"); ax[0].set_title("HFrEF GCST90475983 (31,220 cases)\nSLC5A2 TSS +/- 500 kb")
ax[0].legend(fontsize=7)
rw=pd.DataFrame(json.load(open("/app/analysis/out/gwas_GCST90475983_random_windows.json")))
ax[1].hist(-np.log10(rw["min_p"]), bins=12, color="#3498db", alpha=0.8, label="random 1 Mb windows (n=28)")
ax[1].axvline(-np.log10(1.618e-4), color="red", lw=2, label="SLC5A2 window")
ax[1].set_xlabel("-log10(min p in window)"); ax[1].set_ylabel("windows"); ax[1].legend(fontsize=7)
ax[1].set_title("empirical null of window min-p")
import pandas as pd
mins=pd.read_csv("/app/analysis/out/gwas_GCST90654628_window_minp.tsv", sep="\t")
ax[2].hist(-np.log10(mins["p_value"].astype(float)+1e-300), bins=40, color="#16a085", alpha=0.8, label="all 2,699 1 Mb windows")
ax[2].axvline(-np.log10(5.74e-3), color="red", lw=2, label="SLC5A2 window")
ax[2].set_xlabel("-log10(min p in window)"); ax[2].set_ylabel("windows"); ax[2].legend(fontsize=7)
ax[2].set_title("GCST90654628 (HFrEF, N=473,280)")
plt.tight_layout(); plt.savefig(f"{OUT}/fig2_gwas_locus.png", dpi=140); plt.close()

# --- Fig 3: structural state + contacts
pc=json.load(open("/app/analysis/out/pca_state.json"))
Z=np.array(pc["pc"]); ids=pc["ids"]
lab={"8HEZ":"dapagliflozin","8HG7":"sotagliflozin","8HDH":"canagliflozin","7VSI":"empagliflozin","8HB0":"TA1887",
     "8HIN":"phlorizin","7YNJ":"occluded","9KKQ":"occluded","7YNK":"inward","9KKW":"inward","9KL0":"inward","9KMN":"inward"}
col={"dapagliflozin":"#c0392b","sotagliflozin":"#e67e22","canagliflozin":"#f1c40f","empagliflozin":"#d35400","TA1887":"#e74c3c",
     "phlorizin":"#8e44ad","occluded":"#27ae60","inward":"#2980b9"}
fig,ax=plt.subplots(1,2,figsize=(12,5))
for i,p in enumerate(ids):
    ax[0].scatter(Z[i,0],Z[i,1], s=70, color=col[lab[p]], edgecolor="k", zorder=3)
    ax[0].annotate(p, (Z[i,0],Z[i,1]), fontsize=7, xytext=(4,4), textcoords="offset points")
ax[0].set_xlabel("PC1 (76.3% of variance)"); ax[0].set_ylabel("PC2 (9.3%)")
ax[0].set_title("Inter-residue distance PCA of 12 human SGLT2 structures")
import matplotlib.patches as mp
handles=[mp.Patch(color=v,label=k) for k,v in col.items()]
ax[0].legend(handles=handles, fontsize=6, loc="best")
contacts=[("Gln457",2.64),("Ser287",2.68),("Asn75",2.80),("His80",2.87),("Glu99",3.05),("Lys321",3.14),("Trp291",3.24),
          ("Gly79",3.29),("Phe98",3.31),("Val286",3.43),("Asp454",3.43),("Thr87",3.45),("Val157",3.50),("Ala102",3.51),
          ("Phe453",3.52),("Gly83",3.59),("Tyr526",3.66),("Leu84",3.67),("Tyr290",3.82),("Val95",3.90)]
names=[c[0] for c in contacts][::-1]; vals=[c[1] for c in contacts][::-1]
colors=["#c0392b" if v<3.2 else "#7f8c8d" for v in vals]
ax[1].barh(range(len(names)), vals, color=colors)
ax[1].set_yticks(range(len(names))); ax[1].set_yticklabels(names, fontsize=8)
ax[1].set_xlabel("min distance to dapagliflozin (A)"); ax[1].set_title("8HEZ: residues within 4.0 A of dapagliflozin")
ax[1].axvline(3.2, color="k", ls=":", lw=1)
plt.tight_layout(); plt.savefig(f"{OUT}/fig3_structure.png", dpi=140); plt.close()
print("figures written")
