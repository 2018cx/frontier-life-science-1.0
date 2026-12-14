import collections
import concurrent.futures
import gzip
import hashlib
import json
import os
import pathlib
import random
import shutil
import time

import ahocorasick
import requests


DATA = pathlib.Path('/app/data/geo')
OUT = pathlib.Path(os.environ.get('FUSION_OUT', '/app/analysis/outputs/fusion_singlecell'))
FASTQ_DIR = pathlib.Path(os.environ.get('FASTQ_DIR', '/app/data/fastq'))
KMER_SIZE = int(os.environ.get('KMER_SIZE', '31'))
KEEP_FASTQ = os.environ.get('KEEP_FASTQ', '0') == '1'
RUNS_JSON = pathlib.Path(os.environ.get('FUSION_RUNS_JSON', '/app/data/geo/PRJNA306878_selected_runs.json'))


def build_automaton():
    reference = json.loads((DATA / 'fusion_reference.json').read_text())
    bcr = reference['BCR']['sequence']
    abl = reference['ABL1']['sequence']
    parental_kmers = set()
    for sequence in [bcr, abl]:
        parental_kmers.update(
            sequence[index:index + KMER_SIZE]
            for index in range(len(sequence) - KMER_SIZE + 1)
        )
    automaton = ahocorasick.Automaton()
    junction_labels = {}
    removed = 0
    for bcr_exon in reference['BCR']['exons']:
        for abl_exon in reference['ABL1']['exons']:
            junction = f"BCR_e{bcr_exon['exon']}__ABL1_e{abl_exon['exon']}"
            bcr_end = bcr_exon['cdna_end']
            abl_start = abl_exon['cdna_start']
            minimum_split = max(4, KMER_SIZE // 3)
            for split in range(minimum_split, KMER_SIZE - minimum_split):
                kmer = bcr[bcr_end - split:bcr_end] + abl[abl_start:abl_start + KMER_SIZE - split]
                if len(kmer) != KMER_SIZE or kmer in parental_kmers:
                    removed += 1
                    continue
                junction_labels.setdefault(kmer, set()).add(junction)
    ambiguous = 0
    for kmer, labels in junction_labels.items():
        if len(labels) != 1:
            ambiguous += 1
            continue
        junction = next(iter(labels))
        automaton.add_word(kmer, ('junction', junction, kmer))
        rng = random.Random(kmer)
        for decoy_number in range(5):
            decoy = list(kmer)
            rng.shuffle(decoy)
            decoy = ''.join(decoy)
            if decoy not in parental_kmers and decoy not in junction_labels:
                automaton.add_word(decoy, ('decoy', junction, decoy_number))
    junction_kmers = {kmer: next(iter(labels)) for kmer, labels in junction_labels.items() if len(labels) == 1}
    automaton.make_automaton()
    metadata = {
        'kmer_size': KMER_SIZE,
        'bcr_transcript': reference['BCR']['transcript_id'],
        'abl_transcript': reference['ABL1']['transcript_id'],
        'candidate_junctions': len(reference['BCR']['exons']) * len(reference['ABL1']['exons']),
        'junction_kmers': len(junction_kmers),
        'parental_kmers_removed': removed,
        'ambiguous_junction_kmers_removed': ambiguous,
        'automaton_entries': len(automaton),
    }
    (OUT / 'reference_metadata.json').write_text(json.dumps(metadata, indent=2))
    print('reference', metadata, flush=True)
    return automaton


def reverse_complement(sequence):
    return sequence.translate(str.maketrans('ACGTNacgtn', 'TGCANtgcan'))[::-1]


def md5sum(path):
    digest = hashlib.md5()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def download_run(run):
    FASTQ_DIR.mkdir(parents=True, exist_ok=True)
    paths = run['fastq_ftp'].split(';')
    expected = run['fastq_md5'].split(';')
    index = next((i for i, path in enumerate(paths) if path.endswith('_1.fastq.gz')), 0)
    remote = 'https://' + paths[index]
    target = FASTQ_DIR / paths[index].rsplit('/', 1)[-1]
    if target.exists() and md5sum(target) == expected[index]:
        return target
    target.unlink(missing_ok=True)
    for attempt in range(8):
        try:
            print('downloading', run['sample_title'], remote, 'attempt', attempt + 1, flush=True)
            with requests.get(remote, stream=True, timeout=300) as response:
                response.raise_for_status()
                with target.open('wb') as handle:
                    for chunk in response.iter_content(8 * 1024 * 1024):
                        if chunk:
                            handle.write(chunk)
            observed = md5sum(target)
            if observed != expected[index]:
                raise ValueError(f"{run['run_accession']} MD5 mismatch: {observed} != {expected[index]}")
            return target
        except Exception:
            target.unlink(missing_ok=True)
            if attempt == 7:
                raise
            time.sleep(2 + attempt)


def scan_sample(run, automaton):
    started = time.time()
    target = download_run(run)
    counts = collections.Counter()
    decoy_counts = collections.Counter()
    supporting = collections.defaultdict(list)
    total_reads = 0
    with gzip.open(target, 'rb') as handle:
        while True:
            header = handle.readline()
            if not header:
                break
            sequence = handle.readline().strip().decode('ascii')
            handle.readline()
            handle.readline()
            total_reads += 1
            read_id = header[1:].split()[0].decode('ascii')
            hits = set()
            for oriented_sequence in (sequence, reverse_complement(sequence)):
                for _, value in automaton.iter(oriented_sequence):
                    hits.add(value)
            read_junctions = {value[1] for value in hits if value[0] == 'junction'}
            for junction in read_junctions:
                counts[junction] += 1
                if len(supporting[junction]) < 50:
                    supporting[junction].append({'read_id': read_id, 'sequence': sequence})
            for value in hits:
                if value[0] == 'decoy':
                    decoy_counts[value[1]] += 1
            if total_reads % 5_000_000 == 0:
                print(run['sample_title'], total_reads, 'reads', round(time.time() - started, 1), 's', flush=True)
    result = {
        'sample_title': run['sample_title'],
        'sample_accession': run.get('sample_accession', ''),
        'strand_scan': 'forward_and_reverse_complement',
        'run_accession': run['run_accession'],
        'total_reads': total_reads,
        'junction_counts': dict(counts.most_common()),
        'decoy_counts': dict(decoy_counts.most_common()),
        'supporting_reads': dict(supporting),
        'elapsed_seconds': time.time() - started,
    }
    (OUT / f"{run['run_accession']}.json").write_text(json.dumps(result, indent=2))
    if not KEEP_FASTQ:
        target.unlink(missing_ok=True)
    print('finished', run['sample_title'], total_reads, counts.most_common(5), flush=True)
    return result


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    runs = json.loads(RUNS_JSON.read_text())
    selected = runs
    automaton = build_automaton()
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as executor:
        futures = [executor.submit(scan_sample, run, automaton) for run in selected]
        results = [future.result() for future in concurrent.futures.as_completed(futures)]
    summary = {
        result['run_accession']: {
            'sample_title': result['sample_title'],
            'total_reads': result['total_reads'],
            'junction_counts': result['junction_counts'],
            'decoy_counts': result['decoy_counts'],
        }
        for result in results
    }
    (OUT / 'summary.json').write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == '__main__':
    main()
