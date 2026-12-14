import json, math, os
from collections import defaultdict
import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio import SeqIO
from Bio.Align import PairwiseAligner

OUT='/app/analysis'
ids=['3BDJ','8J79','3AMZ','6ABU','2E3T','2CKJ','6AC4']
all_contacts={}
for acc in ids:
    d=MMCIF2Dict(f'{OUT}/pdb_cif/{acc}.cif')
    asym=d['_struct_asym.id']; ent=d['_struct_asym.entity_id']; ent_to_asym=defaultdict(list)
    for a,e in zip(asym,ent): ent_to_asym[e].append(a)
    desc=d['_entity.pdbx_description']; ent_desc=dict(zip(d['_entity.id'],desc))
    # atom table
    def col(k): return d[k]
    rows=[]
    for vals in zip(col('_atom_site.group_PDB'),col('_atom_site.label_asym_id'),col('_atom_site.label_comp_id'),col('_atom_site.label_seq_id'),col('_atom_site.label_atom_id'),col('_atom_site.type_symbol'),col('_atom_site.Cartn_x'),col('_atom_site.Cartn_y'),col('_atom_site.Cartn_z'),col('_atom_site.label_alt_id'),col('_atom_site.occupancy')):
        rows.append(vals)
    # Resolve ligands of interest by component id, using all non-water/non-cofactor entities.
    comps={'oxypurinol':'141','urate':'URC'}
    found={}
    for name,cid in comps.items():
        lig=[r for r in rows if r[2]==cid]
        if not lig: continue
        # prefer first ligand copy and highest occupancy atoms
        lig_asym=lig[0][1]
        lig=[r for r in lig if r[1]==lig_asym and r[0]=='HETATM']
        best_alt={}
        for atom in lig:
            key=atom[4]
            if key not in best_alt or float(atom[10])>float(best_alt[key][10]):
                best_alt[key]=atom
        lig=list(best_alt.values())
        xyz=np.array([[float(r[6]),float(r[7]),float(r[8])] for r in lig])
        prot=[r for r in rows if r[0]=='ATOM' and r[5]!='H']
        pxyz=np.array([[float(r[6]),float(r[7]),float(r[8])] for r in prot])
        dists=np.linalg.norm(xyz[:,None,:]-pxyz[None,:,:],axis=2)
        ii,jj=np.unravel_index(np.argsort(dists,axis=None)[:30],dists.shape)
        pairs=[]
        for i,j in zip(ii,jj):
            r=lig[i]; p=prot[j]
            pairs.append({'distance_A':round(float(dists[i,j]),3),'ligand_atom':r[4],'protein_chain':p[1],'protein_residue':p[2],'protein_seq_id':p[3],'protein_atom':p[4],'protein_element':p[5]})
        # nearest molybdenum atom (element MO)
        mo=[r for r in rows if r[5]=='MO']
        mo_pairs=[]
        for m in mo:
            mxyz=np.array([float(m[6]),float(m[7]),float(m[8])])
            for i,x in enumerate(xyz):
                mo_pairs.append({'distance_A':round(float(np.linalg.norm(x-mxyz)),3),'ligand_atom':lig[i][4],'mo_chain':m[1],'mo_residue':m[2],'mo_atom':m[4]})
        found[name]={'component_id':cid,'asym_id':lig_asym,'entity_id':ent_to_asym.get(lig_asym),'atom_count':len(lig),'nearest_protein_contacts':pairs,'nearest_molybdenum_contacts':sorted(mo_pairs,key=lambda x:x['distance_A'])[:10]}
    # Metal coordination connections involving ligand component 141 or URC.
    conn=[]
    for k in d:
        if not k.startswith('_struct_conn.'): continue
    keys=['_struct_conn.id','_struct_conn.conn_type_id','_struct_conn.ptnr1_label_asym_id','_struct_conn.ptnr1_label_comp_id','_struct_conn.ptnr1_label_seq_id','_struct_conn.ptnr1_label_atom_id','_struct_conn.ptnr2_label_asym_id','_struct_conn.ptnr2_label_comp_id','_struct_conn.ptnr2_label_seq_id','_struct_conn.ptnr2_label_atom_id','_struct_conn.pdbx_dist_value']
    for vals in zip(*(d[k] for k in keys)):
        rec=dict(zip(keys,vals))
        if rec['_struct_conn.ptnr1_label_comp_id'] in ['141','URC'] or rec['_struct_conn.ptnr2_label_comp_id'] in ['141','URC']:
            conn.append(rec)
    all_contacts[acc]={'entity_descriptions':ent_desc,'ligands':found,'ligand_connections':conn}

# Sequence identity and mapping of contacting residues.
d=MMCIF2Dict(f'{OUT}/pdb_cif/3BDJ.cif')
bovine=''.join(d['_entity_poly.pdbx_seq_one_letter_code_can'][0].split())
human=str(next(SeqIO.parse(f'{OUT}/XDH_P47989.fasta','fasta')).seq)
aligner=PairwiseAligner(); aligner.mode='global'; aligner.match_score=2; aligner.mismatch_score=-1; aligner.open_gap_score=-5; aligner.extend_gap_score=-0.5
alignment=aligner.align(human,bovine)[0]
# Map bovine 1-based sequence positions to human positions from aligned blocks.
mapping={}; matches=0; aligned=0
for (h0,h1),(b0,b1) in zip(*alignment.aligned):
    for h,b in zip(range(h0,h1),range(b0,b1)):
        mapping[b+1]=h+1; aligned+=1; matches+=human[h]==bovine[b]
seqres={'bovine_length':len(bovine),'human_length':len(human),'aligned_positions':aligned,'identical_positions':matches,'identity_over_aligned':matches/aligned,'identity_over_bovine':matches/len(bovine),'alignment_score':float(alignment.score)}
contacts=all_contacts['3BDJ']['ligands']['oxypurinol']['nearest_protein_contacts']
for c in contacts:
    try:
        b=int(c['protein_seq_id']); c['human_seq_position']=mapping.get(b); c['human_residue']=human[mapping[b]-1] if b in mapping else None
    except Exception: pass
all_contacts['3BDJ_sequence_comparison']=seqres
json.dump(all_contacts,open(f'{OUT}/structure_contacts.json','w'),indent=2)
print('SEQUENCE',json.dumps(seqres,indent=2))
for acc in ids:
    print('\n',acc,all_contacts[acc]['entity_descriptions'])
    for name,v in all_contacts[acc]['ligands'].items():
        print(name,'atoms',v['atom_count'],'nearest protein',v['nearest_protein_contacts'][:8])
        print(name,'nearest Mo',v['nearest_molybdenum_contacts'][:5])
    print('connections',all_contacts[acc]['ligand_connections'])
print('\nOXYPURINOL 3BDJ mapped contacts')
for c in contacts:
    print(c)
