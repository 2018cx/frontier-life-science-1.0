from fetch import *
import re
d={f:geo(i)+f for i in [104782,114007,152805] for f in re.findall('href="(GSE[^" ]+)"',open(str(i)).read()) if 'RAW' not in f or i==152805}
d.update({str(i)+'mat.gz':geo(i,f'matrix/GSE{i}_series_matrix.txt.gz') for i in [57218,114007,104782,152805,169454,220243]})
d.update({'2FZ.sdf':'https://files.rcsb.org/ligands/download/2FZ_ideal.sdf','vina':'https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/v1.2.5/vina_1.2.5_linux_x86_64'})
batch(d)
