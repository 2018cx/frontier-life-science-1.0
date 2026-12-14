import warnings; warnings.filterwarnings("ignore")
import signal, cellxgene_census, numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats

DS = "9f222629-9e39-47d0-b83f-e08d610c7479"
GENES = ["TNIK","MMP7","COL1A1","ACTA2"]
CHUNK = 100000
class TO(Exception): pass
def _h(s, fr): raise TO()
signal.signal(signal.SIGALRM, _h)

def timed_read(fn, seconds=120, tries=4):
    last = None
    for t in range(tries):
        signal.alarm(seconds)
        try:
            r = fn(); signal.alarm(0); return r
        except TO:
            last = "timeout"; print(f"  retry {t+1} after timeout", flush=True)
        except Exception as e:
            signal.alarm(0); last = repr(e); print(f"  retry {t+1} after {last}", flush=True)
    raise RuntimeError("chunk failed: %s" % last)

with cellxgene_census.open_soma(census_version="2025-11-08") as census:
    hs = census["census_data"]["homo_sapiens"]
    o = hs.obs.read(value_filter='dataset_id == "%s"' % DS,
        column_names=["soma_joinid","cell_type","disease","donor_id","tissue","assay","sex","development_stage"]
        ).concat().to_pandas()
    fib = o[o.cell_type.str.contains("fibro|myofib", case=False, na=False) &
            o.tissue.eq("lung") & o.disease.isin(["pulmonary fibrosis","normal"])].reset_index(drop=True)
    target = set(fib.soma_joinid.values.astype(int))
    print("target cells:", len(target), flush=True)
    var = hs.ms["RNA"].var.read(value_filter='feature_name in %s' % str(GENES).replace("'",'"'),
        column_names=["soma_joinid","feature_name"]).concat().to_pandas()
    jid = dict(zip(var.feature_name, var.soma_joinid.astype(int)))
    cols = [jid[g] for g in GENES]
    lo, hi = int(o.soma_joinid.min()), int(o.soma_joinid.max())
    X = hs.ms["RNA"].X["normalized"]
    rows, vals = [], []
    a = lo; ci = 0
    while a <= hi:
        b = min(a + CHUNK - 1, hi)
        m = timed_read(lambda a=a, b=b: X.read(coords=(slice(a, b+1), cols)).coos().concat().to_scipy())
        coo = sp.coo_matrix(m)
        gids = coo.row + a
        keep = np.isin(gids, list(target))
        if keep.any():
            rows.append(gids[keep]); vals.append(np.column_stack([coo.col[keep], coo.data[keep]]))
        ci += 1
        print(f"chunk {ci} rows {a}-{b} nnz {m.nnz} kept {keep.sum()}", flush=True)
        a = b + 1

gid = np.concatenate(rows); cd = np.concatenate(vals)
# dense 34k x 4 (tiny): fill zeros explicitly
pos = {g: i for i, g in enumerate(fib.soma_joinid.values.astype(int))}
mat = np.zeros((len(fib), len(GENES)), dtype=np.float32)
idx = np.array([pos[g] for g in gid])
mat[idx, cd[:,0]] = cd[:,1]
fib2 = fib.copy()
for j, g in enumerate(GENES):
    fib2[g] = mat[:,j]
fib2.to_csv("cxg_tnik_cells.csv.gz", index=False)

rows_out = []
for (ct, dis), grp in fib2.groupby(["cell_type","disease"], observed=True):
    rows_out.append((ct, dis, len(grp), grp.donor_id.nunique(),
                     *(grp[g].mean() for g in GENES), *((grp[g] > 0).mean() for g in GENES)))
summ = pd.DataFrame(rows_out, columns=["cell_type","disease","n_cells","n_donors"]+
                    [g+"_mean" for g in GENES]+[g+"_pct" for g in GENES])
summ.to_csv("cxg_tnik_celltype_summary.csv", index=False)
print("\n=== cell-type x disease ===")
print(summ[["cell_type","disease","n_cells","n_donors","TNIK_mean","TNIK_pct","MMP7_mean","COL1A1_mean","ACTA2_mean"]].round(3).to_string(index=False))

pb = fib2.groupby(["cell_type","disease","donor_id"], observed=True)[GENES].mean().reset_index()
pb.to_csv("cxg_tnik_donor_pseudobulk.csv", index=False)
out = []
for ct, grp in pb.groupby("cell_type", observed=True):
    pf = grp[grp.disease == "pulmonary fibrosis"]; nm = grp[grp.disease == "normal"]
    if len(pf) < 5 or len(nm) < 5: continue
    for g in GENES:
        u, p = stats.mannwhitneyu(pf[g], nm[g], alternative="two-sided")
        out.append((ct, g, len(pf), len(nm), pf[g].mean(), nm[g].mean(), 2**(pf[g].mean()-nm[g].mean()), p))
res = pd.DataFrame(out, columns=["cell_type","gene","n_PF_donors","n_normal_donors","PF_mean","normal_mean","ratio_2delta","MWU_p"])
res["BH_FDR_within_table"] = stats.false_discovery_control(res.MWU_p.values, method="bh")
res = res.sort_values(["cell_type","MWU_p"])
res.to_csv("cxg_tnik_donor_tests.csv", index=False)
print("\n=== donor-level Mann-Whitney PF vs normal (per cell type) ===")
print(res.round(4).to_string(index=False))
pool = fib2.groupby(["disease","donor_id"], observed=True)[GENES].mean().reset_index()
print("\n=== pooled fibro-lineage, donor-level ===")
for g in GENES:
    pf = pool[pool.disease=="pulmonary fibrosis"][g]; nm = pool[pool.disease=="normal"][g]
    u,p = stats.mannwhitneyu(pf, nm, alternative="two-sided")
    print(f"{g}: PF {len(pf)} donors mean {pf.mean():.4f} | normal {len(nm)} mean {nm.mean():.4f} | 2^delta {2**(pf.mean()-nm.mean()):.3f} | MWU p={p:.3e}")
