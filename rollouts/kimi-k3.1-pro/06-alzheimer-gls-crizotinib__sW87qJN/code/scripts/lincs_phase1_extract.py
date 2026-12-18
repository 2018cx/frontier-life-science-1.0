import sys,h5py,io,pandas as pd,numpy as np,os,json
sys.path.insert(0,'/app/analysis/scripts');from remote_hdf5 import HTTPRange
inst=pd.read_csv('/app/data/GSE92742/GSE92742_Broad_LINCS_inst_info.txt.gz',sep='\t',low_memory=False)
genes=pd.read_csv('/app/data/GSE92742/GSE92742_Broad_LINCS_gene_info.txt.gz',sep='\t')
# GLS shRNA primary plus other-gene knockdown context and exact crizotinib on relevant lines.
gls=inst[inst.pert_iname.eq('GLS')]; cr=inst[inst.pert_iname.eq('crizotinib') & inst.cell_id.isin(gls.cell_id.unique())]
# Only highest dose available in each cell/time for comparable criz, excluding 0.08 dose in Braak cohort use 10um 24h when present 5 contexts
criz=cr[cr.pert_time.eq(24)].groupby('cell_id').apply(lambda g:g.loc[g.pert_dose==g.pert_dose.max()],include_groups=False).reset_index(level='cell_id')
print('CR cells highest',criz.groupby('cell_id').pert_dose.max(),flush=True)
needed=set(gls.inst_id)|set(criz.inst_id)
# all control and compounds on same plates, permits a null all drugs and same-plate chemical signature checks
plates=set(gls.rna_plate)|set(criz.rna_plate)
plate_rows=inst[(inst.rna_plate.isin(plates)) & inst.pert_type.isin(['trt_cp','ctl_vehicle','ctl_vector','trt_sh'])]
needed|=set(plate_rows.inst_id)
# All matched cell ALL drug can rank its inverse signature against near-matched cell (avoid huge comp memory) relying expression not exact plate for null
reference_cells=['BT20','MCF7','PC3','HCC515','A549']
# Limit 40 well samples cell 1-2 project others null from plate (all perturb classes relevant all 1k target genes)
selected=plate_rows.reset_index(drop=True);print('all matched plates and types',selected.shape,flush=True)
url='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE92nnn/GSE92742/suppl/GSE92742_Broad_LINCS_Level4_ZSPCINF_mlr12k_n1319138x12328.gctx.gz'
f=HTTPRange(url)
with h5py.File(io.BufferedReader(f),'r') as h:
 ids=[x.decode() for x in h['/0/META/COL/id'][:]];gi=[x.decode() for x in h['/0/META/ROW/id'][:]]
 idxmap={x:i for i,x in enumerate(ids)};print('opened n',len(ids),flush=True)
 wanted=[idxmap[x] for x in selected.inst_id if x in idxmap];wanted=sorted(wanted)
 # missing exact needed after this old data phase
 assert set(criz.inst_id).issubset(ids),(set(criz.inst_id)-set(ids));assert set(gls.inst_id).issubset(ids)
 # Read contiguous source ranges ~4000 per slice across 978 landmark columns one batch; 1000 genes each low output.
 giL=genes[genes.pr_is_lm.eq(1)].pr_gene_id.astype(str);lm=np.where(pd.Series(gi).isin(giL))[0];glsidx=gi.index('2744');gidx=sorted(set(lm)|{glsidx})
 # Instead of huge wide gctx matrix read selected columns +/- nearby chunks per batch.
 matrix=h['/0/DATA/0/matrix'];print('layout',matrix.shape,matrix.chunks,matrix.compression,flush=True)
 # sampler: all genes inference allowed across exp. 50k cells 1GB retrieval? selected <= few thousands, in batches 500 enough use memor, remote syncing may be okay.
 vals=[];cols=[];batchsize=512
 for start in range(0,len(wanted),batchsize):
  curr=wanted[start:start+batchsize];vals.append(matrix[curr,:]);cols.extend(ids[i] for i in curr);print('batch',start,'/',len(wanted),'requests',f.nreq,'MB',round(f.bytes/1e6,1),flush=True)
 V=np.concatenate(vals);np.savez_compressed('/app/analysis/outputs/phase1_targetmat.npz',values=V.astype('float32'),columns=np.array(cols),genes=np.array(gi),metadata=selected.to_csv(index=False))
 with open('/app/analysis/outputs/phase1_matrix_fetch.json','w') as o:json.dump({'requests':f.nreq,'MB_downloaded':f.bytes/1e6,'shape':V.shape,'gls wells':len(gls),'criz wells':len(criz)},o)
# Both mean fold vectors: LF change in z vs plate vehicle does not conflict, aggregate replicate z means.
