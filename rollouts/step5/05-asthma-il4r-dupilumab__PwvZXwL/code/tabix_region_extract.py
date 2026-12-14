import gzip
import struct
import subprocess
import sys
import zlib
from pathlib import Path

CHROMOSOME = '16'
START = 26300000
END = 28300000
OUT = Path('/app/analysis/gwas_regions')
OUT.mkdir(parents=True, exist_ok=True)


def parse_tbi(path):
    raw_data = Path(path).read_bytes()
    data = gzip.decompress(raw_data)
    if data[:4] != b'TBI\x01':
        raise ValueError('Not a TBI index')
    offset = 4
    n_ref, format_, col_seq, col_beg, col_end, meta, skip, l_nm = struct.unpack_from('<8i', data, offset)
    offset += 32
    names = data[offset:offset + l_nm].decode().rstrip('\x00').split('\x00')
    offset += l_nm
    references = []
    for ref_index in range(n_ref):
        n_bin = struct.unpack_from('<i', data, offset)[0]
        offset += 4
        chunks = []
        for _ in range(n_bin):
            bin_id, n_chunk = struct.unpack_from('<II', data, offset)
            offset += 8
            for _ in range(n_chunk):
                begin, end = struct.unpack_from('<QQ', data, offset)
                offset += 16
                chunks.append((begin, end))
        n_intv = struct.unpack_from('<i', data, offset)[0]
        offset += 4
        linear = list(struct.unpack_from(f'<{n_intv}Q', data, offset))
        offset += 8 * n_intv
        references.append({'name': names[ref_index] if ref_index < len(names) else str(ref_index),
                           'chunks': chunks, 'linear': linear})
    if offset > len(data):
        raise ValueError('Index parse overrun')
    return references, {'n_ref': n_ref, 'format': format_, 'col_seq': col_seq,
                        'col_beg': col_beg, 'col_end': col_end, 'meta': meta,
                        'skip': skip, 'bytes_parsed': offset, 'file_bytes': len(data), 'compressed_file_bytes': len(raw_data)}


def virtual_parts(virtual):
    return virtual >> 16, virtual & 0xffff


def extract(source_id, directory_id):
    url = f'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/{directory_id}/{source_id}/harmonised/{source_id}.h.tsv.gz'
    index_path = f'/app/data/tabix/{source_id}.h.tsv.gz.tbi'
    references, index_summary = parse_tbi(index_path)
    ref_index = next(i for i, ref in enumerate(references) if ref['name'] == CHROMOSOME)
    linear = references[ref_index]['linear']
    start_interval = START >> 14
    end_interval = (END >> 14) + 1
    start_virtual = next((value for value in linear[start_interval:] if value), 0)
    end_virtual = next((value for value in linear[min(end_interval, len(linear)):] if value), None)
    if end_virtual is None:
        end_virtual = max(end for _, end in references[ref_index]['chunks'])
    start_compressed, start_uncompressed = virtual_parts(start_virtual)
    end_compressed, end_uncompressed = virtual_parts(end_virtual)
    if end_compressed <= start_compressed:
        raise ValueError(f'Invalid range {start_virtual}-{end_virtual}')
    range_end = end_compressed - 1
    partial = OUT / f'{source_id}.region.partial.tsv.gz'
    command = ['curl', '--http1.1', '--retry', '12', '--retry-all-errors', '--connect-timeout', '30',
               '-fsSL', '-r', f'{start_compressed}-{range_end}', url, '-o', str(partial)]
    subprocess.run(command, check=True)
    rows = []
    with gzip.open(partial, 'rt') as handle:
        for line in handle:
            if line.startswith('#'):
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 2 or fields[0] != CHROMOSOME:
                continue
            position = int(fields[1])
            if START <= position <= END:
                rows.append(line)
    header = f'chromosome\tbase_pair_location\teffect_allele\tother_allele'
    header_proc = subprocess.run(
        ['curl', '--http1.1', '--retry', '12', '--retry-all-errors', '--connect-timeout', '30',
         '-fsSL', '-r', '0-65535', url], stdout=subprocess.PIPE, check=True)
    decompressed = zlib.decompressobj(16 + zlib.MAX_WBITS).decompress(header_proc.stdout)
    header = decompressed.splitlines()[0].decode()
    output = OUT / f'{source_id}.region.tsv'
    with open(output, 'w') as handle:
        handle.write(header + '\n')
        handle.writelines(rows)
    partial.unlink()
    summary = dict(index_summary)
    summary.update({'source_id': source_id, 'url': url, 'chromosome': CHROMOSOME,
                    'genomic_start': START, 'genomic_end': END,
                    'start_virtual_offset': start_virtual, 'end_virtual_offset': end_virtual,
                    'start_uncompressed_offset': start_uncompressed,
                    'end_uncompressed_offset': end_uncompressed,
                    'http_range': f'{start_compressed}-{range_end}',
                    'downloaded_compressed_bytes': partial.stat().st_size if partial.exists() else range_end - start_compressed + 1,
                    'n_region_rows': len(rows), 'output': str(output)})
    return summary


if __name__ == '__main__':
    sources = [line.split() for line in open('/app/analysis/sources.tsv') if line.strip()]
    summaries = []
    for source_id, directory_id, label in sources:
        print('Extracting', source_id, label, flush=True)
        summary = extract(source_id, directory_id)
        summaries.append(summary)
        print(summary, flush=True)
    import json
    json.dump(summaries, open(OUT / 'extraction_summary.json', 'w'), indent=2)
