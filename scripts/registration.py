# Codex | 2026-12-20 08:53 Montréal | Optional geometric audit on shared slides and slides with image exceptions
from pathlib import Path
import json,os,tarfile,tempfile,shutil
import h5py,pandas as pd,numpy as np
from PIL import Image
from inputs import data,out,config,sha,validate_stage
from spatial import slide

def extra(code):
    # Only the three pinned files are read from each archive. Ignore symbolic links.
    r,=[r for r in config('slides') if r['slide']==code]
    keys={r['member']:r['sha256'] for r in config('registration') if r['slide']==code}
    assert len(keys)==3
    folder=data/'registration'/code
    prefix='P-1S-R-3K-'+code+'-54-D/'
    if not folder.exists():
        folder.parent.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(dir=folder.parent) as work:
            tmp=Path(work)/code
            tmp.mkdir()
            with tarfile.open(data/r['file'],'r|gz',bufsize=2**20) as tar:
                for member in tar:
                    if not member.name.startswith(prefix):continue
                    name=member.name[len(prefix):]
                    if name not in keys:continue
                    assert member.isfile() and member.size<2**30
                    with (tmp/Path(name).name).open('xb') as fp:shutil.copyfileobj(tar.extractfile(member),fp,2**20)
            for key,v in keys.items():assert sha(tmp/Path(key).name)==v
            tmp.rename(folder)
    for key,v in keys.items():assert sha(folder/Path(key).name)==v
    return folder

def project(matrix,xy):
    M=np.asarray(matrix)
    h=xy@M[:,:2].T+M[:,2]
    assert np.isfinite(h).all() and (np.abs(h[:,2])>1e-10).all()
    return h[:,:2]/h[:,2:]

def audit(code):
    src=extra(code)
    path=validate_stage(code)
    pq=pd.read_parquet(path/'binned_outputs/square_008um/spatial/tissue_positions.parquet')
    alt=pd.read_csv(src/'tissue_positions_list.csv',float_precision='round_trip')
    assert set(alt)==set(pq) and len(alt)==len(pq) and pq.barcode.is_unique and alt.barcode.is_unique
    alt=alt.set_index('barcode').loc[pq.barcode]
    assert np.array_equal(alt[pq.columns.drop('barcode')].values,pq.drop(columns='barcode').values)
    with h5py.File(src/'feature_slice.h5') as h:
        meta=json.loads(h.attrs['metadata_json'])
        T=meta['transform_matrices']
        mask=h['masks/square_008um']
        assert json.loads(mask.attrs['metadata_json'])['binning_scale']==4 and meta['spot_pitch']==2
        mrow=mask['row'][:].astype(np.int64)
        mcol=mask['col'][:].astype(np.int64)
        assert np.all(mask['data'][:]==1)
    assert meta['sample_id']=='P-1S-R-3K-'+code+'-54-D'
    grid=pq[['array_col','array_row']].to_numpy(dtype=np.int64)
    labels=mrow*838+mcol
    assert len(np.unique(labels))==len(labels)==int(pq.in_tissue.sum())
    assert np.array_equal(np.isin(grid[:,1]*838+grid[:,0],labels),pq.in_tissue.to_numpy(dtype=bool))
    xy=pq[['pxl_col_in_fullres','pxl_row_in_fullres']].values
    spots=4*grid+1.5
    micro=project(T['spot_colrow_to_microscope_colrow'],spots)
    q=project(T['spot_colrow_to_cytassist_colrow'],project(T['microscope_colrow_to_spot_colrow'],xy))
    direct=project(T['spot_colrow_to_cytassist_colrow'],spots)
    diff=np.max(abs(micro-xy))
    delta=np.max(abs(direct-q))
    assert max(diff,delta)<.01
    with Image.open(src/'cytassist_image.tiff') as img:
        assert img.tag_v2.get(274,1)==1
        inside=((q>=0)&(q<img.size)).all(axis=1)
    _,z,*_=slide(code)
    flagged=z.index[(z.total>=10)&~z.inside]
    ix=pd.Index(pq.barcode).get_indexer(flagged)
    assert (ix>=0).all()
    return dict(slide=code,grid=len(pq),tissue=len(z),flagged=len(ix),located=int(inside[ix].sum()),
                microscope_error=diff,instrument_error=delta)

if __name__=='__main__':
    rows=[]
    for code in sorted({r['slide'] for r in config('registration')}):
        rows.append(audit(code))
        print('Checked',code,flush=True)
    assert len(rows)==9
    pd.DataFrame(rows).to_csv(out/'registration.csv',index=False)
    print('PASS registration')
