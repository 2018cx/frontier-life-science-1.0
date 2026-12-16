import sys, time, resource
sys.path.insert(0,'/app/analysis')
import rda_stream as R, numpy as np, pandas as pd
def wide(path, gene_col="gene_name", line_col="depmap_id", val_col="dependency", out=None):
    t0=time.time()
    d=R.load(path); obj=list(d.values())[0]; cols=R.df_columns(obj)
    g=cols[gene_col].value; l=cols[line_col].value; v=cols[val_col].value.astype(np.float32)
    ug,gidx=np.unique(g.ids,return_inverse=True)
    ul,lidx=np.unique(l.ids,return_inverse=True)
    M=np.full((len(ug),len(ul)),np.nan,dtype=np.float32)
    M[gidx,lidx]=v
    genes=np.array(g.strings,dtype=object)[ug]; lines=np.array(l.strings,dtype=object)[ul]
    if out:
        np.save(out+".npy",M)
        pd.DataFrame({"gene":genes}).to_csv(out+"_genes.csv",index=False)
        pd.DataFrame({"depmap_id":lines}).to_csv(out+"_lines.csv",index=False)
    print(out,"matrix",M.shape,"nan frac %.4f"%np.isnan(M).mean(),"%.1fs peak %.2f GB"%(time.time()-t0,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6))
    return M,genes,lines
if __name__=="__main__":
    wide("/app/analysis/depmap/rnai_19Q3.rda",out="/app/analysis/depmap/rnai_19Q3_wide")
