from rangefile import RangeFile
import h5py,sys
u='https://lincs-dcic.s3.amazonaws.com/LINCS-sigs-2021/gctx/cd-coefficient/'+sys.argv[1]+'_coeff_mat.gctx'
f=RangeFile(u)
with h5py.File(f,'r') as h:
 for p in ['/0/META/COL/id','/0/META/ROW/id','/0/DATA/0/matrix']:
  print('opening',p,flush=True); d=h[p]; print(p,d.shape,d.dtype,d.chunks,d.compression,d.id.get_offset(),flush=True)
  print(p,d[:3] if 'META' in p else d[:3,:4],flush=True)
 print('calls',f.calls)
