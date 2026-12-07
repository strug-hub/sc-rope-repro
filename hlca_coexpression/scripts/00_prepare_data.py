#!/usr/bin/env python3
"""Stream the exact public H5AD snapshot to the original QC/healthy-core inputs.

Avoids materializing the 4-billion-entry raw matrix or a second 50 GB H5AD.
Applies cell and gene quality filters in the original order, then selects healthy core epithelial cells.
"""
from pathlib import Path
import argparse,csv,gzip,hashlib,json,sys,time
import h5py,numpy as np,scipy.sparse as sparse
ROOT=Path(__file__).resolve().parents[1]
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(16*1024*1024),b''):h.update(b)
 return h.hexdigest()
def resolve(p):
 p=Path(p).expanduser();return p if p.is_absolute() else ROOT/p
def read_col(group,name):
 node=group[name]
 if isinstance(node,h5py.Group):
  cats=node['categories'][()];codes=node['codes'][()];cats=cats.astype(str)
  out=np.full(len(codes),'',dtype=object);ok=codes>=0;out[ok]=cats[codes[ok]];return out
 out=node[()]
 if out.dtype.kind in 'SO':out=out.astype(str)
 return out
def main():
 parser=argparse.ArgumentParser();parser.add_argument('--config',default=str(ROOT/'config/paths.json'));parser.add_argument('--chunk-cells',type=int,default=8192)
 args=parser.parse_args();cfg=json.loads(Path(args.config).read_text());src=json.loads((ROOT/'config/data_source.json').read_text())
 raw=resolve(cfg['raw_h5ad']);out=resolve(cfg['work_dir'])/'prepared';out.mkdir(parents=True,exist_ok=True)
 if (out/'PREPARED.json').exists():
  receipt=json.loads((out/'PREPARED.json').read_text())
  if receipt['raw_sha256']!=src['sha256']:raise ValueError('Completed preprocessing used another raw snapshot')
  for name,digest in receipt['output_sha256'].items():
   if sha(out/name)!=digest:raise ValueError(f'Changed prepared file: {name}')
  print('Verified completed preprocessing; skipping.');return
 if any(out.iterdir()):raise RuntimeError('Incomplete preprocessing directory; inspect and use a new work directory, rather than overwrite it.')
 if raw.stat().st_size!=src['size_bytes']:raise ValueError('Wrong snapshot size')
 print('Checking complete input SHA-256...',flush=True)
 if sha(raw)!=src['sha256']:raise ValueError('Wrong snapshot checksum')
 started=time.time()
 with h5py.File(raw,'r') as f:
  x=f['raw/X'];assert x.attrs['encoding-type']=='csr_matrix';n,g=map(int,x.attrs['shape']);assert (n,g)==(src['expected_raw_cells'],src['expected_raw_genes'])
  ptr=x['indptr'][()];obs=f['obs'];var=f['raw/var'];names=read_col(var,'feature_name');ids=read_col(var,var.attrs['_index']);cellids=read_col(obs,obs.attrs['_index'])
  mito=np.char.startswith(np.asarray(names,dtype=str).astype(str),'MT-')
  condition=read_col(obs,'lung_condition');allowed=np.isin(condition,['CF','Healthy'])
  totals=np.zeros(n);detected=np.zeros(n,dtype=np.int32);mitopct=np.full(n,np.nan);keep=np.zeros(n,dtype=bool);gene_detection=np.zeros(g,dtype=np.int64)
  def block(a,b):
   lo,hi=int(ptr[a]),int(ptr[b]);z=sparse.csr_matrix((x['data'][lo:hi].astype(np.float64),x['indices'][lo:hi],ptr[a:b+1]-lo),shape=(b-a,g));z.sum_duplicates();z.eliminate_zeros();z.sort_indices();return z
  for a in range(0,n,args.chunk_cells):
   b=min(n,a+args.chunk_cells)
   if not allowed[a:b].any():continue
   z=block(a,b);total=np.asarray(z.sum(axis=1)).ravel();det=np.diff(z.indptr);mt=np.asarray(z[:,mito].sum(axis=1)).ravel()
   pct=np.divide(mt,total,out=np.full(b-a,np.nan),where=total>0)*100
   ok=allowed[a:b]&(total>=500)&(total<=100000)&(det>=300)&(det<=6000)&(pct<=20)
   totals[a:b]=total;detected[a:b]=det;mitopct[a:b]=pct;keep[a:b]=ok
   if ok.any():gene_detection+=np.bincount(z[ok].indices,minlength=g)
   if a//args.chunk_cells%20==0:print(f'QC cells scanned: {b:,}/{n:,}',flush=True)
  genes=gene_detection>=300
  donor=read_col(obs,'donor_id');healthy=keep&(condition=='Healthy');d,c=np.unique(donor[healthy],return_counts=True);valid=d[c>=100]
  final=healthy&np.isin(donor,valid)&(read_col(obs,'core_or_extension')=='core')&(read_col(obs,'ann_level_1')=='Epithelial')
  ix=np.flatnonzero(final);gi=np.flatnonzero(genes);assert keep.sum()==1083664,('post-QC cell count',keep.sum());assert genes.sum()==27614,('post-QC gene count',genes.sum());assert len(ix)==250149,('healthy-core epithelial cell count',len(ix));assert len(np.unique(donor[ix]))==102
  print(f'QC complete: {keep.sum():,} cells; {len(gi):,} genes; final {len(ix):,} cells / 102 donors',flush=True)
  with h5py.File(out/'counts.h5','w') as dst:
   dat=dst.create_dataset('x',shape=(0,),maxshape=(None,),dtype='float64',chunks=(1048576,),compression='gzip',compression_opts=1)
   ind=dst.create_dataset('i',shape=(0,),maxshape=(None,),dtype='int32',chunks=(1048576,),compression='gzip',compression_opts=1)
   pp=[0];nnz=0
   for a in range(0,n,args.chunk_cells):
    b=min(n,a+args.chunk_cells)
    if not final[a:b].any():continue
    z=block(a,b)[final[a:b]][:,genes].tocsr();z.sort_indices();size=len(z.data)
    dat.resize((nnz+size,));ind.resize((nnz+size,));dat[nnz:]=z.data;ind[nnz:]=z.indices.astype(np.int32)
    pp.extend((z.indptr[1:]+nnz).tolist());nnz+=size
    if a//args.chunk_cells%20==0:print(f'Export cells scanned: {b:,}/{n:,}; stored entries {nnz:,}',flush=True)
   assert nnz<np.iinfo(np.int32).max;dst.create_dataset('p',data=np.asarray(pp,dtype=np.int32));dst.create_dataset('dim',data=np.asarray([len(gi),len(ix)],dtype=np.int32))
  with gzip.open(out/'features.csv.gz','wt',newline='') as stream:
   w=csv.writer(stream);w.writerow(['count_row_id','feature_name']);w.writerows(zip(ids[gi],names[gi]))
  fields=['donor_id','cell_type','sex','anatomical_region_ccf_score','dataset','smoking_status','study','sample','ann_finest_level','core_or_extension','lung_condition','ann_level_1','assay']
  columns=[read_col(obs,k)[ix] for k in fields]
  with gzip.open(out/'cells.csv.gz','wt',newline='') as stream:
   w=csv.writer(stream);w.writerow(['cell_id']+fields+['detected','subsets_Mito_percent','pre_filter_total_UMI']);w.writerows(zip(cellids[ix],*columns,detected[ix],mitopct[ix],totals[ix]))
 receipt=dict(raw_sha256=src['sha256'],raw_cells=n,raw_genes=g,cells_post_qc=int(keep.sum()),genes_post_qc=int(genes.sum()),healthy_core_epithelial_cells=len(ix),donors=102,
  elapsed_seconds=time.time()-started,output_sha256={p.name:sha(p) for p in sorted(out.iterdir()) if p.is_file()},python=sys.version,versions={p:__import__(p).__version__ for p in ['numpy','scipy','h5py']})
 (out/'PREPARED.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps({k:v for k,v in receipt.items() if k!='output_sha256'},indent=2))
if __name__=='__main__':main()
