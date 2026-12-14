import json
import pathlib
import requests


ROOT = pathlib.Path('/app/data/geo')
HEADERS = {'Accept': 'application/json'}


def get_json(url):
    response = requests.get(url, headers=HEADERS, timeout=120)
    response.raise_for_status()
    return response.json()


def get_text(url):
    response = requests.get(url, headers={'Accept': 'text/plain'}, timeout=120)
    response.raise_for_status()
    return response.text


def main():
    output = {}
    for gene in ['BCR', 'ABL1']:
        annotation = get_json(
            f'https://rest.ensembl.org/lookup/symbol/homo_sapiens/{gene}?expand=1'
        )
        transcript_id = annotation['canonical_transcript'].split('.')[0]
        transcript = get_json(
            f'https://rest.ensembl.org/lookup/id/{transcript_id}?expand=1'
        )
        fasta = get_text(
            f'https://rest.ensembl.org/sequence/id/{transcript_id}?type=cdna;content-type=text/x-fasta'
        ).strip()
        sequence = ''.join(fasta.splitlines()[1:]).upper()
        exons = sorted(transcript['Exon'], key=lambda exon: exon['start'], reverse=transcript['strand'] == -1)
        offset = 0
        boundaries = []
        for exon_number, exon in enumerate(exons, start=1):
            length = exon['end'] - exon['start'] + 1
            boundaries.append({
                'exon': exon_number,
                'genomic_start': exon['start'],
                'genomic_end': exon['end'],
                'cdna_start': offset,
                'cdna_end': offset + length,
            })
            offset += length
        if offset != len(sequence):
            raise ValueError(f'{gene}: exon length sum {offset} != cDNA length {len(sequence)}')
        (ROOT / f'{gene}_canonical.fasta').write_text(fasta + '\n')
        output[gene] = {
            'transcript_id': transcript_id,
            'sequence': sequence,
            'exons': boundaries,
        }
        print(gene, transcript_id, len(sequence), len(exons))
    (ROOT / 'fusion_reference.json').write_text(json.dumps(output, indent=2))


if __name__ == '__main__':
    main()
