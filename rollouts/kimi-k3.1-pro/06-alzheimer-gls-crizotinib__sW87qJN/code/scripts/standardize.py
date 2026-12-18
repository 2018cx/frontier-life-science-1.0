import gzip,csv,io
from pathlib import Path
p=Path('/app/analysis/scripts/standardize_note.txt')
p.write_text('Use gzip for .gz inputs; preserve Python indentation; metadata joined on exact names, not guessed demultiplexed donors.\n')
for fn,old,new in [
 ('/app/analysis/scripts/remote_hdf5.py',' def readinto',' def readinto')]:pass
p=Path('/app/analysis/scripts/remote_hdf5.py');s=p.read_text();
lines=s.splitlines();new=[];inside=False
for l in lines:
 if l.startswith('if __name__'):inside=True;new.append(l);continue
 if inside:
  if l.strip() and not l.startswith((' ','\t')):inside=False;new.append(l);continue
  if l.strip():new.append(' '+l);continue
 new.append(l)
p.write_text('\n'.join(new)+'\n')
p=Path('/app/analysis/scripts/analyze_single_nuclei.py');s=p.read_text().replace("open('/app/data/GSE138852/GSE138852_counts.csv.gz')","gzip.open('/app/data/GSE138852/GSE138852_counts.csv.gz','rt')");s='import gzip\n'+s;p.write_text(s)
p=Path('/app/analysis/scripts/analyze_braak_microarrays.py');s=p.read_text().replace("h=next(clean).rstrip().split('\\t')","h=[x.strip(chr(34)) for x in next(clean).rstrip().split('\\t')]");p.write_text(s)
p=Path('/app/analysis/scripts/analyze_crizotinib_replicates.py');s=p.read_text().replace("mm[['title','cell','drug','concentration (um)']]","mm.reset_index()[['title','cell','drug','concentration (um)']]");p.write_text(s)
