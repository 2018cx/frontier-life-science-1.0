import os, glob, numpy as np, pandas as pd

def read_agilent(path):
    with open(path, encoding="utf-8", errors="replace") as f:
        lines = f.readlines()
    start = next(i for i, ln in enumerate(lines) if ln.startswith("FEATURES"))
    fline = lines[start].rstrip("\n").split("\t")
    if len(fline) > 1:
        header = fline[1:]
        data_start = start + 1
    else:
        header = lines[start + 1].rstrip("\n").split("\t")
        data_start = start + 2
    idx = {name: header.index(name) for name in
           ["ProbeName", "SystematicName", "ControlType", "gProcessedSignal", "gIsWellAboveBG"]}
    rows = []
    for ln in lines[data_start:]:
        if not ln.startswith("DATA") or not ln.strip():
            break
        c = ln.rstrip("\n").split("\t")[1:]
        try:
            rows.append((c[idx["ProbeName"]], c[idx["SystematicName"]],
                         int(float(c[idx["ControlType"]])),
                         float(c[idx["gProcessedSignal"]]),
                         int(float(c[idx["gIsWellAboveBG"]]))))
        except (ValueError, IndexError):
            continue
    return pd.DataFrame(rows, columns=["probe", "sysname", "control", "signal", "abovebg"])

def load_matrix(directory):
    frames = {}
    for path in sorted(glob.glob(os.path.join(directory, "GSM*.txt"))):
        d = read_agilent(path)
        d = d[(d.control == 0) & (d.signal > 0)].copy()
        d = d.drop_duplicates(subset="probe", keep="first")
        frames[os.path.basename(path).split("_")[0]] = d.set_index("probe")["signal"]
    return pd.DataFrame(frames)

def quantile_log2(mat):
    logm = np.log2(mat)
    sorted_vals = np.sort(logm.values, axis=0)
    mean_sorted = sorted_vals.mean(axis=1)
    out = logm.copy()
    for col in logm.columns:
        order = logm[col].argsort().values
        out.iloc[order, out.columns.get_loc(col)] = mean_sorted
    return out

def probe_gene_map(directory, gene_map):
    ref2gene = {}
    for g, refs in gene_map.items():
        for r in refs:
            ref2gene.setdefault(r, set()).add(g)
    probe2gene, probe2ref = {}, {}
    path = sorted(glob.glob(os.path.join(directory, "GSM*.txt")))[0]
    d = read_agilent(path)
    for _, r in d[d.control == 0].iterrows():
        base = r.sysname.split(".")[0]
        if base in ref2gene:
            probe2gene[r.probe] = sorted(ref2gene[base])
            probe2ref[r.probe] = base
    return probe2gene, probe2ref

def gene_matrix(norm_mat, directory, gene_map):
    probe2gene, probe2ref = probe_gene_map(directory, gene_map)
    means = norm_mat.mean(axis=1)
    chosen = {}
    for probe, genes in probe2gene.items():
        if probe not in means.index:
            continue
        for g in genes:
            if g not in chosen or means[probe] > means[chosen[g]]:
                chosen[g] = probe
    gmat = pd.DataFrame({g: norm_mat.loc[p] for g, p in chosen.items()})
    return gmat, chosen, probe2ref
