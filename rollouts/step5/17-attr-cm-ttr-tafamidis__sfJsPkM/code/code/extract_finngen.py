import gzip
import hashlib
import json
import pathlib
import struct
import sys
import urllib.request
import zlib

import numpy as np
import pandas as pd
from scipy.stats import norm

ROOT = pathlib.Path('/app/analysis')
RAW = ROOT / 'raw'
RESULTS = ROOT / 'results'
RELEASE = 'r13'
BUCKET = f'https://storage.googleapis.com/finngen-public-data-{RELEASE}/summary_stats'
REGION = ('18', 31_585_000, 31_605_000)
PHENOTYPES = ['E4_AMYLNAS', 'E4_AMYL_ORGAN', 'E4_AMYL_SCNDSYST', 'I9_CORATHER']


def fetch_bytes(url, headers=None):
    request = urllib.request.Request(url, headers=headers or {'User-Agent': 'evidence-rebuild/1.0'})
    with urllib.request.urlopen(request, timeout=180) as response:
        return response.read(), dict(response.headers)


def decompress_partial(data):
    decoder = zlib.decompressobj(31)
    return decoder.decompress(data).decode()


def parse_tbi(data):
    raw = gzip.decompress(data)
    if raw[:4] != b'TBI\x01':
        raise ValueError('Not a tabix index')
    pos = 4
    n_ref = struct.unpack_from('<i', raw, pos)[0]
    pos += 28
    name_length = struct.unpack_from('<i', raw, pos)[0]
    pos += 4
    names = raw[pos:pos + name_length].decode().rstrip('\0').split('\0')
    pos += name_length
    if len(names) != n_ref:
        raise ValueError('Reference count mismatch')
    refs = {}
    for name in names:
        n_bin = struct.unpack_from('<i', raw, pos)[0]
        pos += 4
        bins = []
        for _ in range(n_bin):
            bin_id, n_chunk = struct.unpack_from('<Ii', raw, pos)
            pos += 8
            chunks = []
            for _ in range(n_chunk):
                begin, end = struct.unpack_from('<QQ', raw, pos)
                pos += 16
                chunks.append((begin, end))
            bins.append((bin_id, chunks))
        n_interval = struct.unpack_from('<i', raw, pos)[0]
        pos += 4
        intervals = list(struct.unpack_from('<' + 'Q' * n_interval, raw, pos))
        pos += 8 * n_interval
        refs[name] = {'bins': bins, 'intervals': intervals}
    return refs


def extract(phenotype):
    filename = f'finngen_{RELEASE.upper()}_{phenotype}.gz'
    base = f'{BUCKET}/{filename}'
    local_path = RAW / filename
    index_path = RAW / (filename + '.tbi')
    if not index_path.exists():
        data, _ = fetch_bytes(base + '.tbi')
        index_path.write_bytes(data)
    refs = parse_tbi(index_path.read_bytes())
    chromosome, start, end = REGION
    intervals = refs[chromosome]['intervals']
    first = start >> 14
    last = end >> 14
    begin = intervals[first] & ~0xFFFF
    finish = intervals[last + 1] & ~0xFFFF
    if local_path.exists():
        header_data, _ = fetch_bytes(base, {'Range': 'bytes=0-65535',
                                            'User-Agent': 'evidence-rebuild/1.0'})
        header = decompress_partial(header_data).split('\n', 1)[0]
        locus_rows = []
        with gzip.open(local_path, 'rt') as handle:
            streamed_header = handle.readline().rstrip('\n')
            if streamed_header != header:
                raise ValueError('Local and remote headers differ')
            for line in handle:
                chromosome, position = line.split('\t', 2)[:2]
                position = int(position)
                if chromosome == REGION[0] and position > end:
                    break
                if chromosome == REGION[0] and start <= position <= end:
                    locus_rows.append(line.rstrip('\n'))
        fetched_bytes = local_path.stat().st_size
        content_range = 'local full file'
    else:
        header_data, _ = fetch_bytes(base, {'Range': 'bytes=0-65535',
                                            'User-Agent': 'evidence-rebuild/1.0'})
        header = decompress_partial(header_data).split('\n', 1)[0]
        data, headers = fetch_bytes(base, {'Range': f'bytes={begin}-{finish - 1}',
                                          'User-Agent': 'evidence-rebuild/1.0'})
        text = decompress_partial(data)
        locus_rows = []
        for line in text.splitlines():
            if not line or line.startswith('#'):
                continue
            position = int(line.split('\t', 1)[0])
            if start <= position <= end:
                locus_rows.append(line)
        fetched_bytes = len(data)
        content_range = headers.get('content-range')
    if not header.startswith('#chrom'):
        raise ValueError('Unexpected summary-statistics header')
    output = '\n'.join([header] + locus_rows) + '\n'
    path = RAW / f'{filename}.TTR_locus.tsv'
    path.write_text(output)
    frame = pd.read_csv(path, sep='\t')
    frame['beta'] = pd.to_numeric(frame['beta'], errors='coerce')
    frame['sebeta'] = pd.to_numeric(frame['sebeta'], errors='coerce')
    frame['pval'] = pd.to_numeric(frame['pval'], errors='coerce')
    frame['p_recomputed'] = 2 * norm.sf(np.abs(frame['beta'] / frame['sebeta']))
    frame['or'] = np.exp(frame['beta'])
    frame['or_low'] = np.exp(frame['beta'] - 1.96 * frame['sebeta'])
    frame['or_high'] = np.exp(frame['beta'] + 1.96 * frame['sebeta'])
    frame['phenotype'] = phenotype
    lead = frame.loc[frame['pval'].idxmin()]
    summary = {
        'phenotype': phenotype, 'file': base, 'region': REGION,
        'index_sha256': hashlib.sha256(index_path.read_bytes()).hexdigest(),
        'locus_sha256': hashlib.sha256(path.read_bytes()).hexdigest(),
        'compressed_bytes_fetched': fetched_bytes, 'http_content_range': content_range,
        'n_variants': len(frame),
        'lead_variant': lead['rsids'], 'lead_position': int(lead['pos']),
        'lead_ref': lead['ref'], 'lead_alt': lead['alt'], 'lead_beta': float(lead['beta']),
        'lead_se': float(lead['sebeta']), 'lead_or': float(lead['or']),
        'lead_or_low': float(lead['or_low']), 'lead_or_high': float(lead['or_high']),
        'lead_pval': float(lead['pval']), 'lead_p_recomputed': float(lead['p_recomputed']),
        'lead_bonferroni_p': min(1.0, float(lead['pval']) * len(frame)),
    }
    frame.to_csv(RESULTS / f'finngen_{phenotype}_TTR_locus.tsv', sep='\t', index=False)
    return frame, summary


def main():
    frames = []
    summaries = []
    for phenotype in (sys.argv[1:] or PHENOTYPES):
        try:
            frame, summary = extract(phenotype)
            frames.append(frame)
            summaries.append(summary)
            print(json.dumps(summary, indent=2))
        except Exception as exc:
            summaries.append({'phenotype': phenotype, 'error': repr(exc)})
            print(phenotype, 'ERROR', repr(exc))
    if frames:
        pd.concat(frames, ignore_index=True).to_csv(RESULTS / 'finngen_combined_TTR_locus.tsv', sep='\t', index=False)
    (RESULTS / 'finngen_locus_summary.json').write_text(json.dumps(summaries, indent=2) + '\n')


if __name__ == '__main__':
    main()
