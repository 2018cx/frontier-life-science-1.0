import fsspec,h5py,sys,time,requests
s='https://lincs-dcic.s3.amazonaws.com/LINCS-sigs-2021/gctx/cd-coefficient/'
for k in sys.argv[1:]:
 u=s+k+'_coeff_mat.gctx?range_v2=1'
 with fsspec.open(u,'rb',block_size=2**18,cache_type='blockcache',cache_options={'maxblocks':120},timeout=80) as f:
  print(k,'filesize',f.size,flush=True)
  with h5py.File(f,'r') as h:
   def desc(n,o):
    if hasattr(o,'shape'): print(n,o.shape,o.dtype,o.chunks,o.compression,o.id.get_offset(),o[:3] if 'id' in n.lower() else '',flush=True)
   h.visititems(desc)
