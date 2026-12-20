# Codex | 2026-12-20 08:48 Montréal | 8 µm archive audit and exploratory single-slide summaries
import gc,gzip,json
from pathlib import Path
import numpy as np,pandas as pd,h5py
from scipy.sparse import csr_matrix
from PIL import Image
from inputs import config,validate_stage,out

def slide(code):
    path=validate_stage(code)
    binpath=path/'binned_outputs/square_008um'
    with h5py.File(binpath/'filtered_feature_bc_matrix.h5') as h:
        m=h['matrix']
        genes=pd.Index(m['features/name'].asstr()[:])
        ids=pd.Index(m['features/id'].asstr()[:])
        names=pd.Index(m['barcodes'].asstr()[:])
        X=csr_matrix((m['data'][:],m['indices'][:],m['indptr'][:]),shape=tuple(m['shape'][:][::-1]))
    assert X.shape==(len(names),18085) and X.has_canonical_format and len(genes)==len(ids)==18085
    assert X.data.min()>=0 and np.array_equal(X.data,X.data.astype('int32'))
    X=X.astype('int32')
    with gzip.open(binpath/'filtered_feature_bc_matrix/barcodes.tsv.gz','rt') as f:
        assert pd.Index(f.read().splitlines()).equals(names) and names.is_unique
    ref=pd.read_csv(binpath/'filtered_feature_bc_matrix/features.tsv.gz',sep='\t',header=None,keep_default_na=False)
    assert ids.is_unique and ids.equals(pd.Index(ref[0])) and genes.equals(pd.Index(ref[1]))
    assert set(genes[genes.duplicated()])=={'TBCE','HSPA14','TMSB15B'}
    assert set(['DEC1','MARC1','MARC2']+['MARCH'+str(i) for i in range(1,12)])<=set(genes)
    positions=pd.read_parquet(binpath/'spatial/tissue_positions.parquet')
    assert positions.barcode.is_unique
    tissue=positions.loc[positions.in_tissue==1].set_index('barcode')
    assert len(tissue)==len(names) and names.isin(tissue.index).all()
    z=tissue.loc[names].copy()
    assert z.index.equals(names) and not z.duplicated(['array_row','array_col']).any()
    xy=z[['pxl_col_in_fullres','pxl_row_in_fullres']].to_numpy(dtype=float)
    factors=json.loads((binpath/'spatial/scalefactors_json.json').read_text())
    assert factors['bin_size_um']==8 and np.isfinite(xy).all()
    z['inside']=True
    for resolution in ('hires','lowres'):
        with Image.open(path/'spatial'/('tissue_'+resolution+'_image.png')) as im:
            scaled=xy*factors['tissue_'+resolution+'_scalef']
            z['inside']&=((scaled>=0)&(scaled<im.size)).all(axis=1)
    z['total']=np.asarray(X.sum(axis=1)).ravel()
    metrics=pd.read_csv(path/'metrics_summary.csv').iloc[0]
    assert metrics['Sample ID']=='P-1S-R-3K-'+code+'-54-D'
    for key,number in [('Number of Bins Under Tissue',len(z)),('Mean Genes Under Tissue per Bin',X.count_nonzero()/len(z)),
                       ('Mean UMIs Under Tissue per Bin',z.total.mean()),('Total Genes Detected Under Tissue',int((X.sum(axis=0)>0).sum()))]:
        assert np.isclose(metrics[key+' 8 µm'],number,rtol=1e-9,atol=1e-10)
    return X,z,genes,ids,factors

def mask_counts(total,inside):
    return {'all_retained':total>=10,'both_images':(total>=10)&inside}

def run():
    records=[]
    sums=[]
    curves=[]
    for item in config('slides'):
        code=item['slide']
        X,z,genes,ids,_=slide(code)
        keep=z.total>=10
        status='shared' if '-' in item['file'] else ('excluded' if code=='B05' else 'single')
        records.append(dict(slide=code,status=status,tissue_bins=len(z),above_10=int((z.total>10).sum()),
                             at_10=int((z.total==10).sum()),retained=int(keep.sum()),off_image=int((keep&~z.inside).sum())))
        for cutoff in range(10,101,10):
            curves.append([code,cutoff,len(z),int((z.total>cutoff).sum()),int((z.total>=cutoff).sum())])
        if status=='single':
            for gene in ('ERBB2','AREG','CTSB','CTSL'):
                i,=np.flatnonzero(genes==gene)
                values=X[:,i].toarray().ravel()
                for label,m in mask_counts(z.total.to_numpy(),z.inside.to_numpy()).items():
                    library=int(z.total.to_numpy()[m].sum())
                    assert library>0
                    count=int(values[m].sum())
                    sums.append([code,label,gene,ids[i],int(m.sum()),library,count,count*1e6/library,float((values[m]>0).mean())])
        print('Slide checked',code,flush=True)
        del X,z
        gc.collect()
    assert len(records)==16 and len(sums)==88
    pd.DataFrame(records).to_csv(out/'slides.csv',index=False)
    pd.DataFrame(curves,columns=['slide','cutoff','bins','strict','inclusive']).to_csv(out/'retention.csv',index=False)
    df=pd.DataFrame(sums,columns=['slide','scope','symbol','id','bins','library','count','cpm','fraction_detected'])
    df.to_csv(out/'whole_slide.csv',index=False)
    wide=df.pivot(index=['slide','symbol'],columns='scope',values='cpm')
    wide['difference']=wide.both_images-wide.all_retained
    wide['percent']=100*wide.difference/wide.all_retained.replace(0,np.nan)
    wide.to_csv(out/'image_sensitivity.csv')
    print('PASS spatial')

if __name__=='__main__':run()
