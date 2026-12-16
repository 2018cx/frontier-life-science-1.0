import gzip,xml.etree.ElementTree as et
for k in ['vxml','vxml2']:
 j=et.parse(gzip.open(k));print(k,[(r.get('chain')+r.get('resnum'),r.get('rscc')) for r in j.iter('ModelledSubgroup') if (r.get('chain') in ['H','M'] and r.get('resnum') in ['29','105','106']) or (r.get('chain') in ['A','B'] and r.get('resnum') in ['434','483','572','578'])])
