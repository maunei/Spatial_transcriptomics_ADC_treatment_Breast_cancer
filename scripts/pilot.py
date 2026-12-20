# Codex | 2026-12-20 08:49 Montréal | Exploratory B01 pooling diagnostic, no identification or fragment effects
import os,tarfile,shutil,tempfile,gc,json
from pathlib import Path
import numpy as np,pandas as pd,scipy.sparse as sp
from scipy.ndimage import binary_erosion
from scipy.spatial import cKDTree
from skimage.filters import threshold_otsu
from inputs import out,verified
from spatial import slide

def reference():
    import anndata as ad
    dest=verified('GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz')
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        location=Path(tmp)
        keep=['metadata.csv','count_matrix_barcodes.tsv','count_matrix_genes.tsv','count_matrix_sparse.mtx']
        with tarfile.open(dest,'r|gz',bufsize=2**20) as archive:
            for member in archive:
                key=Path(member.name).name
                if key not in keep:continue
                assert member.isfile()
                with (location/key).open('xb') as fp:shutil.copyfileobj(archive.extractfile(member),fp,2**20)
        cells=pd.Index((location/keep[1]).read_text().splitlines())
        genes=pd.Index((location/keep[2]).read_text().splitlines())
        labels=pd.read_csv(location/keep[0],index_col=0,keep_default_na=False)
        assert genes.is_unique and cells.is_unique and labels.index.is_unique and set(labels.index)==set(cells)
        meta=labels.loc[cells,['celltype_major']].copy()
        meta.celltype_major=meta.celltype_major.str.replace('[ -]','_',regex=True).astype('category')
        assert meta.celltype_major.nunique()==9 and sum(meta.celltype_major=='Plasmablasts')==3524
        file=location/keep[3]
        with file.open() as fp:
            for line_no,line in enumerate(fp):
                if not line.startswith('%'):break
        ng,nc,nz=map(int,line.split())
        assert (ng,nc,nz)==(29733,100064,177994136) and (ng,nc)==(len(genes),len(cells))
        triplets=np.empty((3,nz),dtype='int32')
        n=0
        for block in pd.read_csv(file,skiprows=line_no+1,sep=r'\s+',header=None,chunksize=2000000,dtype='int32'):
            triplets[:,n:n+len(block)]=block.values.T
            n+=len(block)
        assert n==nz and triplets[2].min()>0
        triplets[:2]-=1
        X=sp.coo_matrix((triplets[2],(triplets[1],triplets[0])),shape=(nc,ng)).tocsr()
        assert X.nnz==nz and X.sum()==714388253
        return ad.AnnData(X,obs=meta,var=pd.DataFrame(index=genes))

def raster(row,col,values,fill):
    assert len(row)==len(col)==len(values)
    a=np.full((int(row.max())+1,int(col.max())+1),fill,dtype=values.dtype)
    assert len(np.unique(row.astype(np.int64)*a.shape[1]+col))==len(row)
    a[row,col]=values
    return a

def mask(row,col,prop):
    image=raster(row,col,prop,np.nan)
    win=np.lib.stride_tricks.sliding_window_view(np.pad(image,1,constant_values=np.nan),(3,3))
    smooth=np.nanmedian(win[row,col],axis=(1,2))
    assert np.isfinite(smooth).all() and np.ptp(smooth)>0
    cutoff=threshold_otsu(smooth.astype(float),nbins=256)
    inside=smooth>cutoff
    area=raster(row,col,inside,False)
    edge=(area&~binary_erosion(area))[row,col]
    assert edge.any() and not np.any(edge&~inside)
    return inside,edge,float(cutoff),smooth

def distance(xy,vessel):
    assert np.isfinite(xy).all() and vessel.any()
    tree=cKDTree(xy[vessel])
    d=tree.query(xy,k=1,workers=1)[0]
    for i in np.linspace(0,len(xy)-1,min(32,len(xy)),dtype=int):
        assert np.isclose(d[i],np.linalg.norm(xy[vessel]-xy[i],axis=1).min(),atol=1e-9,rtol=0)
    return d

def run():
    import anndata as ad,tacco as tc
    np.random.seed(800)
    ref=reference()
    gc.collect()
    X,obs,symbols,ids,scale=slide('B01')
    use=obs.total.to_numpy()>=10
    obs=obs.loc[use].copy()
    obs.index.name=None
    a=ad.AnnData(X[use],obs=obs,var=pd.DataFrame(index=symbols))
    a.var_names_make_unique()
    del X
    assert a.shape==(130966,18085) and len(a.var_names.intersection(ref.var_names))==16726
    labels=tc.tl.annotate(a.copy(),ref,annotation_key='celltype_major')
    assert labels.index.is_unique and set(labels.index)==set(obs.index) and set(labels)==set(ref.obs.celltype_major)
    prop=labels.loc[obs.index]
    assert np.isfinite(prop.values).all() and prop.values.min()>=0 and np.allclose(prop.sum(1),1,atol=1e-6,rtol=0)
    del ref,a
    gc.collect()
    results={}
    for name,ok in [('all_retained',np.ones(len(obs),bool)),('both_images',obs.inside.to_numpy())]:
        z=obs[ok]
        row,col=z.array_row.to_numpy(),z.array_col.to_numpy()
        xy=z[['pxl_col_in_fullres','pxl_row_in_fullres']].values*scale['microns_per_pixel']
        cancer,edge,ct,cs=mask(row,col,prop.Cancer_Epithelial.values[ok])
        _,vessel,vt,vs=mask(row,col,prop.Endothelial.values[ok])
        d=distance(xy,vessel)
        results[name]=dict(bins=len(row),tumour_threshold=ct,vessel_threshold=vt,tumour_bins=int(cancer.sum()),
                           tumour_edge_bins=int(edge.sum()),vessel_edge_bins=int(vessel.sum()),
                           mean_um=float(d[cancer].mean()),edge_mean_um=float(d[edge].mean()))
        if name=='all_retained':
            pd.DataFrame(dict(cancer=cs,endothelial=vs),index=z.index).to_parquet(out/'pilot_smoothed.parquet')
    (out/'pilot.json').write_text(json.dumps(results,indent=2)+'\n')
    print(results)
    print('PASS pilot')
if __name__=='__main__':run()
