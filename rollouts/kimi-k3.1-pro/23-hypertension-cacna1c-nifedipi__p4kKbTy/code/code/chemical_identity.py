"""Bare SDF/mmCIF element and formula checks, with no activity-database queries."""
import collections,gemmi
for filename in ['6JP5','8WE8','8HMB']:
 block=gemmi.cif.read(f'analysis/data/{filename}.cif').sole_block()
 table=block.find('_chem_comp.',['id','formula'])
 print(filename,[(r[0],r[1]) for r in table if r[0] in ['C5U','6UB','A1AC8']])
for name in ['nifedipine','amlodipine']:
 lines=open(f'analysis/data/{name}.sdf').read().splitlines();n=int(lines[3][:3]);atoms=collections.Counter()
 for line in lines[4:4+n]:atoms[line[31:34].strip()]+=1
 print(name,'heavy element count',atoms,'hydrogens excluded')
