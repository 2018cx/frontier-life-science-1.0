"""GEO helpers: series-matrix download/parse and platform annotation."""
import net, gzip, io, os, json, re, pandas as pd, numpy as np
from concurrent.futures import ThreadPoolExecutor
def gse_dir(gse):
    n = re.sub(r'\D', '', gse)
    return f"{gse[:3]}{n[:max(len(n) - 3, 2)]}nnn"
def matrix_path(gse):
    return f"geo/{gse_dir(gse)}/{gse}/matrix/{gse}_series_matrix.txt.gz"
def get_matrix(gse):
    """NCBI answers plain GETs intermittently with 404 from this network, but honours Range requests,
    so series matrices are fetched in ranged pieces (netstream.stream)."""
    import netstream
    dest = matrix_path(gse); full = os.path.join(net.RAW, dest)
    if os.path.exists(full) and os.path.getsize(full) > 0: return full
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse_dir(gse)}/{gse}/matrix/{gse}_series_matrix.txt.gz"
    return netstream.stream(url, dest)
def parse_matrix(path):
    """Parse a GEO series matrix into (expression DataFrame [probes x samples], annotation DataFrame, series meta)."""
    rows = []
    with gzip.open(path, 'rt', errors='replace') as f:
        for line in f:
            rows.append(line.rstrip('\n').split('\t'))
    samples = [x.strip('"') for r in rows if r and r[0] == '!Sample_geo_accession' for x in r[1:]]
    n = len(samples)
    meta = {}
    for r in rows:
        if r and r[0].startswith('!Series_'):
            meta.setdefault(r[0], []).append(r[1:])
    def pad(r):
        r = list(r[1:]) + [''] * n
        return [x.strip('"') for x in r[:n]]
    cols = {}
    for r in rows:
        if r and r[0].startswith('!Sample_characteristics_ch1'):
            key = r[1] if len(r) > 1 and r[1] != '' else 'ch'
            # several lines may share a key; keep them as separate columns in order of appearance
            k = key; i = 1
            while k in cols: i += 1; k = f'{key}#{i}'
            cols[k] = pad(r)
        elif r and r[0] in ('!Sample_title', '!Sample_source_name_ch1', '!Sample_description'):
            cols[r[0].replace('!Sample_', '')] = pad(r)
    ann = pd.DataFrame(cols, index=samples)
    table_start = [i for i, r in enumerate(rows) if r and r[0] == '!series_matrix_table_begin'][0] + 2
    table_end = [i for i, r in enumerate(rows) if r and r[0] == '!series_matrix_table_end'][0]
    ids = [r[0].strip('"') for r in rows[table_start:table_end]]
    vals = np.array([[float(x) if x not in ('', 'null', 'NA', 'NaN') else np.nan for x in (r[1:] + [''] * n)[:n]] for r in rows[table_start:table_end]])
    expr = pd.DataFrame(vals, index=ids, columns=samples)
    return expr, ann, meta
def get_annot(gpl):
    p = f"geo/platforms/{gpl}_annot.tsv.gz"
    dest = net.fetch(f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{gpl[:3]}nnn/{gpl}/annot/{gpl}.annot.gz", p, retries=3)
    return dest
def load_annot(gpl):
    dest = get_annot(gpl)
    rows = []; header = None
    with gzip.open(dest, 'rt', errors='replace') as f:
        for line in f:
            if line.startswith('!') and header is None:
                if line.startswith('!platform_table_begin'): header = []
                continue
            if header is not None:
                if line.startswith('!platform_table_end'): break
                header.append(line.rstrip('\n').split('\t'))
    df = pd.DataFrame(header[1:], columns=header[0])
    return df
def download_all(gses, workers=4):
    with ThreadPoolExecutor(workers) as ex:
        out = []
        for g, f in zip(gses, ex.map(lambda g: (g, g), gses)):
            pass
        futs = {g: ex.submit(get_matrix, g) for g in gses}
        for g, f in futs.items():
            try: out.append(f.result())
            except Exception as e: print('FAILED', g, repr(e)[:120], flush=True)
        return out
if __name__ == '__main__':
    gses = sys.argv[1:] if (sys := __import__('sys')) else []
    for p in download_all(gses, workers=1):
        expr, ann, meta = parse_matrix(p)
        print('=====', p, expr.shape, meta.get('!Series_title'))
        print('platform', meta.get('!Series_platform_id'))
        for c in ann.columns:
            print('  ', c, dict(ann[c].value_counts().head(12)))
