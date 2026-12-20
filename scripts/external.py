# Codex | 2026-12-20 08:44 Montréal | Independently keyed external AREG comparison
# Codex | 2026-12-20 09:10 Montréal | Explicit external analysis and plot input
import gzip,csv,json
import numpy as np,pandas as pd
from scipy import stats
from inputs import out,verified

def run():
    with gzip.open(verified('GSE163882_series_matrix.txt.gz'),'rt') as f:
        rows=list(csv.reader(f,delimiter='\t'))
    def unique(key):
        a=[r[1:] for r in rows if r and r[0]==key]
        assert len(a)==1
        return a[0]
    summary=' '.join(unique('!Series_summary'))
    assert 'pretreatment' in summary.lower()
    keys=[a.split(':')[0].strip() for a in unique('!Sample_title')]
    assert len(keys)==len(set(keys))==222
    meta=pd.DataFrame(index=keys)
    meta['accession']=unique('!Sample_geo_accession')
    for r in rows:
        if r and r[0]=='!Sample_characteristics_ch1':
            k=r[1].split(':')[0]
            assert all(x.startswith(k+':') for x in r[1:])
            meta[k]=[v.split(':',1)[1].strip() for v in r[1:]]
    m=pd.read_csv(verified('GSE163882_all.data.tpms_222Samples.csv.gz'),index_col=0)
    assert set(m)-set(keys)=={'annotation'}
    annot=m.pop('annotation')
    assert abs(m.sum()-1e6).max()<100
    assert m.index.is_unique and len(m.columns)==222 and set(m)==set(keys) and np.isfinite(m.values).all() and m.values.min()>=0
    gene='ENSG00000109321'
    assert 'AREG' in str(annot.loc[gene])
    meta['AREG']=m.loc[gene,keys]
    idx=np.ones(len(meta),bool)
    for k,value in [('estrogen','N'),('progesterone','N'),('her2','P')]:
        idx&=meta[k+' receptor status']==value
    sub=meta.loc[idx,['accession','response to nac','AREG']].copy()
    assert set(sub['response to nac'])=={'pCR','RD'}
    x,y=[sub.loc[sub['response to nac']==k,'AREG'].values for k in ['pCR','RD']]
    assert (len(x),len(y))==(18,8)
    u,p=stats.mannwhitneyu(x,y,alternative='two-sided',method='auto',use_continuity=True)
    assert u==(x[:,None]>y).sum()+.5*(x[:,None]==y).sum()
    ties=np.unique(np.r_[x,y],return_counts=True)[1]
    assert max(ties)>1
    sd=(18*8/12*(27-sum(ties**3-ties)/(26*25)))**.5
    assert np.isclose(2*stats.norm.sf((abs(u-72)-.5)/sd),p)
    res=dict(p=p,U_pCR=u,median_pCR=float(np.median(x)),median_RD=float(np.median(y)),pCR=len(x),RD=len(y),tied_sets=int(sum(ties>1)),min_column_total=float(m.sum().min()),max_column_total=float(m.sum().max()))
    (out/'s8.json').write_text(json.dumps(res,indent=2)+'\n')
    sub[['response to nac','AREG']].to_csv(out/'external_plot.csv',index=False)
    print('PASS external')

if __name__=='__main__':run()
