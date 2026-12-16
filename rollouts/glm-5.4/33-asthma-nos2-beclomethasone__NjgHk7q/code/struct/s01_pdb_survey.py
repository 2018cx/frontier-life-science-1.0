"""Structural survey (RCSB public API, raw structural metadata):
 (a) all PDB entries containing human NOS2 (UniProt P35222) and the non-polymer ligands bound in them
 (b) all PDB entries containing human NR3C1 (GR, P04150) and their ligands
 (c) whether beclomethasone / beclomethasone dipropionate occurs as a ligand in ANY PDB entry"""
import net, json, sys, collections
G = 'https://data.rcsb.org/graphql?query='
def gql(q):
    return json.loads(net.fetch(G + net.urllib.parse.quote(q), quiet=True, retries=3))
def search(uniprot):
    """PDB cross-references from the UniProtKB record itself (raw cross-reference table)."""
    d = json.loads(net.fetch(f'https://rest.uniprot.org/uniprotkb/{uniprot}.json', quiet=True, retries=3))
    return [(x['id'] + '_X', 100.0) for x in d['uniProtKBCrossReferences'] if x['database'] == 'PDB']
out = {}
for name, up in [('NOS2', 'P35228'), ('NR3C1', 'P04150')]:
    hits = search(up)
    ids = sorted({h[0].split('_')[0] for h in hits})
    print(f'\n== {name} ({up}): {len(hits)} polymer entities, {len(ids)} PDB entries')
    # per-entry ligands via GraphQL (chunks)
    lig = collections.defaultdict(set); titles = {}; methods = {}
    for i in range(0, len(ids), 40):
        chunk = ids[i:i+40]
        q = '{entries(entry_ids:%s){rcsb_id struct{title} exptl{method} nonpolymer_entities{nonpolymer_comp{chem_comp{id name}}} polymer_entities{entity_poly{rcsb_sample_sequence_length} rcsb_polymer_entity{pdbx_description}}}}' % json.dumps(chunk)
        d = gql(q)
        if d.get('errors'): print('gql errors', d['errors'][:1]); continue
        for e in d['data']['entries']:
            titles[e['rcsb_id']] = e['struct']['title']; methods[e['rcsb_id']] = e['exptl'][0]['method'] if e['exptl'] else ''
            for np_ in (e['nonpolymer_entities'] or []):
                cc = np_['nonpolymer_comp']['chem_comp']
                lig[e['rcsb_id']].add((cc['id'], cc['name']))
    out[name] = {'entries': ids, 'ligands': {k: sorted(map(list, v)) for k, v in lig.items()}, 'titles': titles, 'methods': methods}
    allc = collections.Counter()
    for k, v in lig.items():
        for c, n in v: allc[(c, n)] += 1
    print('distinct non-polymer components:', len(allc))
    for (c, n), cnt in allc.most_common(): print(f'   {c:8s} {cnt:3d}  {n}')
    print('construct lengths (first 10):', [(e['rcsb_id'], e['polymer_entities'][0]['entity_poly']['rcsb_sample_sequence_length']) for e in d['data']['entries'][:3]])
json.dump(out, open('/app/analysis/tables/pdb_survey.json', 'w'), indent=1)
