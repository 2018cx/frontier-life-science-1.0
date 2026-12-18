from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
import requests,json,time
from Bio import pairwise2
root=Path('/app/data')
r=requests.get('https://rest.ensembl.org/lookup/symbol/homo_sapiens/GLA',params={'expand':'1','content-type':'application/json'},timeout=60);r.raise_for_status();(root/'raw/ensembl_GLA_lookup.json').write_bytes(r.content); j=r.json()
print('locus', {k:j[k] for k in ['id','seq_region_name','start','end','strand','assembly_name']})
for t in j['Transcript']:
 if t.get('is_canonical'):
  print('canonical transcript',t['id'],t['display_name'],'exons',len(t['Exon']));(root/'raw/ensembl_GLA_canonical_transcript.json').write_text(json.dumps(t))
  (root/'derived/GLA_exons.json').write_text(json.dumps(t['Exon']))
  for e in t['Exon']: print(e)
# Bound vs apo numbering must verify metadata not infer it
import gemmi
for p in ['3S5Y','3GXN','3GXT','1R46','4DO5']:
 b=gemmi.cif.read(str(root/f'raw/{p}.cif')).sole_block()
 for tag in ['_struct_ref_seq_dif.','_struct_ref_seq.','_pdbx_struct_special_features.']:
  t=b.find(tag, ['seq_num','seq_id','mon_id','pdbx_strand_id','pdbx_pdb_ins_code','details','auth_seq_num','pdbx_seq_one_letter_code','pdbx_auth_seq_align_beg','pdbx_pdb_strand_id','pdbx_auth_seq_align_beg','db_align_beg'])
  if len(t):print(p,tag,len(t),[[str(x) for x in t[i]] for i in range(min(8,len(t)))])
