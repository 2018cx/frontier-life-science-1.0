"""Parse GEO series-matrix metadata and expression tables without GEOparse."""
import csv, gzip, io, re
import pandas as pd

def _split(line):
    return next(csv.reader([line], delimiter='\t', quotechar='"'))

def read_series_matrix(path):
    meta = {}
    sample_lines = {}
    table_lines = []
    in_table = False
    opener = gzip.open if path.endswith('.gz') else open
    with opener(path, 'rt', errors='replace') as handle:
        for raw in handle:
            line = raw.rstrip('\r\n')
            if line == '!series_matrix_table_begin':
                in_table = True
                continue
            if line == '!series_matrix_table_end':
                in_table = False
                continue
            if in_table:
                table_lines.append(line)
                continue
            if not line or line.startswith('^') or line.startswith('#'):
                continue
            fields = _split(line)
            key, values = fields[0], fields[1:]
            if key.startswith('!Series_'):
                meta.setdefault(key.removeprefix('!'), []).extend(values)
            elif key.startswith('!Sample_'):
                sample_lines.setdefault(key.removeprefix('!Sample_'), []).append(values)
    accessions = sample_lines['geo_accession'][0]
    n = len(accessions)
    samples = pd.DataFrame({'geo_accession': accessions})
    for key, rows in sample_lines.items():
        if len(rows) == 1 and len(rows[0]) == n:
            samples[key] = rows[0]
    # Expand repeated characteristics into columns.
    char_lists = [[] for _ in range(n)]
    for key, rows in sample_lines.items():
        if key.startswith('characteristics_ch'):
            for values in rows:
                if len(values) != n:
                    continue
                for i, value in enumerate(values):
                    char_lists[i].append(value)
    all_keys = []
    for chars in char_lists:
        for value in chars:
            if ':' not in value:
                continue
            k = value.split(':', 1)[0].strip()
            if k not in all_keys:
                all_keys.append(k)
    for k in all_keys:
        samples['char_' + re.sub(r'[^A-Za-z0-9]+', '_', k).strip('_').lower()] = [
            next((v.split(':', 1)[1].strip() for v in chars
                  if ':' in v and v.split(':', 1)[0].strip() == k), None)
            for chars in char_lists
        ]
    expr = None
    if table_lines:
        expr = pd.read_csv(io.StringIO('\n'.join(table_lines)), sep='\t', index_col=0)
        expr.index = expr.index.astype(str)
        expr.columns = expr.columns.astype(str)
    return meta, samples, expr

if __name__ == '__main__':
    import sys
    for path in sys.argv[1:]:
        meta, samples, expr = read_series_matrix(path)
        print('\n', path, 'samples', len(samples), 'expr', None if expr is None else expr.shape)
        for col in samples.columns:
            if col.startswith('char_'):
                print(col, samples[col].dropna().unique()[:30])
