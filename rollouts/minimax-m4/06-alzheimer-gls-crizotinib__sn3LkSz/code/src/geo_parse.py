"""Parse a GEO series_matrix.txt.gz into (sample metadata DataFrame, expression DataFrame)."""
import gzip, sys, re
import pandas as pd, numpy as np

def parse(path, expr=True):
    chars = {}
    simple = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            if not line.startswith("!Sample_"):
                continue
            parts = line.rstrip("\n").split("\t")
            key = parts[0]
            vals = [p.strip('"') for p in parts[1:]]
            if key == "!Sample_characteristics_ch1":
                for i, v in enumerate(vals):
                    if not v:
                        continue
                    k, _, val = v.partition(":")
                    chars.setdefault(i, {})[k.strip()] = {}
                    chars[i][k.strip()][i] = (k.strip(), val.strip())
            elif key in ("!Sample_geo_accession", "!Sample_title", "!Sample_source_name_ch1",
                         "!Sample_platform_id", "!Sample_characteristics_ch1"):
                simple[key] = vals
            else:
                simple.setdefault(key, vals)
        if not expr:
            meta = _build_meta(simple, chars)
            return meta, None
        header = f.readline().rstrip("\n").split("\t")
        header = [h.strip('"') for h in header]
        rows, idx = [], []
        for line in f:
            if line.startswith("!series_matrix_table_end"):
                break
            p = line.rstrip("\n").split("\t")
            idx.append(p[0].strip('"'))
            rows.append(p[1:])
    X = pd.DataFrame(np.array(rows, dtype=object), index=idx, columns=header[1:])
    X = X.apply(pd.to_numeric, errors="coerce")
    meta = _build_meta(simple, chars)
    return meta, X

def _build_meta(simple, chars):
    n = len(simple["!Sample_geo_accession"])
    recs = {gsm: {} for gsm in simple["!Sample_geo_accession"]}
    for key, vals in simple.items():
        for gsm, v in zip(simple["!Sample_geo_accession"], vals):
            recs[gsm][key.replace("!Sample_", "")] = v
    # characteristics are stored per-row dicts keyed by sample index
    for rowdict in chars.values():
        for k, d in rowdict.items():
            for i, (kk, vv) in d.items():
                gsm = simple["!Sample_geo_accession"][i]
                recs[gsm][kk] = vv
    return pd.DataFrame.from_dict(recs, orient="index")
