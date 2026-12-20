# Codex | 2026-12-20 18:46 Montréal | Export S3 comparisons and restrict pathway inputs
# Codex | 2026-12-20 08:43 Montréal | Clinical checks and conditional analyses from original workbooks
from collections import Counter
from fractions import Fraction
from itertools import combinations,product
from zipfile import ZipFile
from xml.etree import ElementTree as ET
import csv,datetime,json,re,sys
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
from inputs import verified,out

def sheet(number):
    """Read the first worksheet of a checksum-verified file. Keep the Excel serial for date cells."""
    with ZipFile(verified(f'mmc{number}.xlsx')) as z:
        strings=[''.join(t.text or '' for t in s.findall('.//{*}t')) for s in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        for _,r in ET.iterparse(z.open('xl/worksheets/sheet1.xml')):
            if not r.tag.endswith('}row') or int(r.get('r'))<=2:continue
            row={}
            for c in r.findall('{*}c'):
                address=c.get('r')
                v=c.findtext('{*}v')
                if v is None:continue
                col=address.rstrip('0123456789')
                if c.get('t')=='s':v=strings[int(v)]
                elif number==4 and col=='A':
                    assert c.get('s')=='3' and v.isdigit()
                    row['_date']=address
                row[col]=v
            if row:yield int(r.get('r')),row
            r.clear()

def clinical_rows():
    s=[r for _,r in sheet(2)]
    assert len(s)==len({r['A'] for r in s})==20 and len({r['B'] for r in s})==13
    return s

def km(times,events):
    assert len(times)==len(events)==len(set(times)) and min(times)>0 and set(events)<={0,1}
    survival=Fraction(1)
    first=None
    for i,(t,event) in enumerate(sorted(zip(times,events))):
        n=len(events)-i
        survival*=Fraction(n-event,n)
        if survival<=Fraction(1,2) and first is None:first=t
        if survival<Fraction(1,2):return first,round((first+t)/2,6)
    return first,first

def median_scenarios(times,reasons):
    """Sensitivity only. Ongoing is censored. Enumerate all other flags without probability weights."""
    assert len(times)==len(reasons) and 0<len(times)<18
    assert set(reasons)<={'Ongoing','Progressive disease','Pneumonitis'}
    a,b=Counter(),Counter()
    for flags in product(*[(0,) if x=='Ongoing' else (0,1) for x in reasons]):
        first,mid=km(times,flags)
        a[str(first)]+=1
        b[str(mid)]+=1
    assert sum(a.values())==sum(b.values())==2**reasons.count('Progressive disease')*2**reasons.count('Pneumonitis')
    return dict(first=dict(a),midpoint=dict(b),
                only_progression=km(times,[int(r=='Progressive disease') for r in reasons]),
                all_except_ongoing=km(times,[int(r!='Ongoing') for r in reasons]))

def clinical():
    s=clinical_rows()
    results={}
    for k,name in [('X','ratio'),('V','copy')]:
        a,b=[[float(r[k]) for r in s if r['Q']==arm and r[k]!='NA'] for arm in ('Sensitive','Resistant')]
        assert [len(a),len(b)]==[9,6] and len(set(a+b))==15
        u,p=stats.mannwhitneyu(a,b,alternative='two-sided',method='exact')
        null=np.array([sum(i)-45 for i in combinations(range(1,16),9)])
        assert u==sum(x>y for x in a for y in b) and abs(p-np.mean(abs(null-27)>=abs(u-27)))<1e-12
        results[name]=dict(n=[len(a),len(b)],medians=[np.median(a),np.median(b)],U=u,p=p)
    ids={}
    for r in s:
        x=(r['K'],float(r['J']),r['H'],r['I'])
        assert ids.setdefault(r['B'],x)==x
        responder=x[2] in ('CR','PR') or (x[2]=='SD' and x[1]>6)
        assert responder or (x[2]=='PD' and x[1]<=6)
        assert (r['Q']=='Sensitive')==(responder and r['L'].startswith('Pre'))
    for group in ['Positive','Low']:
        subset=[(t,best,reason) for g,t,best,reason in ids.values() if g==group]
        results[group]=dict(n=len(subset),responders=sum(b!='PD' for t,b,_ in subset),
                            possible_medians=median_scenarios([v[0] for v in subset],[v[2] for v in subset]))
    for label,records in [('all',s),('eligible',[r for r in s if r['AB']=='Yes'])]:
        results[label]=dict(paired=sum(len({r['L'].split()[0] for r in records if r['B']==pid})==2 for pid in ids),
                            tissues=Counter(r['Q'] for r in records))
    (out/'clinical.json').write_text(json.dumps(results,indent=2)+'\n')

def symbol(row):
    if '_date' not in row:return row['A']
    when=datetime.date(1899,12,30)+datetime.timedelta(days=int(row['A']))
    assert when.year==2026
    if (when.month,when.day)==(12,1):return 'DEC1'
    assert when.month==3 and 1<=when.day<=11
    return 'MARCH'+str(when.day) if when.day>=3 else 'UNRESOLVED_'+row['_date']

# Codex | 2026-12-20 18:46 Montréal | Preserve row-level comparisons with the supplied table
def expression():
    genes=[dict(s3_row=i,group=r['H'],gene=symbol(r),t=float(r['D']),effect=float(r['B']),p=float(r['E']),
                adjusted=float(r['F']),date_cell=r.get('_date','')) for i,r in sheet(4)]
    df=pd.DataFrame(genes)
    assert set(df.group)=={'Positive','Low'} and (df.date_cell!='').sum()==28
    df[df.date_cell!=''][['group','date_cell','gene']].to_csv(out/'dates.csv',index=False)
    results={}
    for g,x in df.groupby('group'):
        assert len(x)==x.gene.nunique()==18085 and x.gene.str.startswith('UNRESOLVED_').sum()==4
        assert np.isfinite(x[['effect','t','p','adjusted']]).all().all() and x.p.between(0,1).all()
        adjusted=multipletests(x.p,method='fdr_bh')[1]
        df.loc[x.index,'recomputed_adjusted']=adjusted
        delta=np.abs(adjusted-x.adjusted)
        df.loc[x.index,'absolute_gap']=delta
        results[g]=dict(rows=len(x),above_tolerance=int(sum(delta>1e-10)),max_abs_error=float(delta.max()),
                        largest_at=x.loc[delta.idxmax(),'gene'],opposite_sign=int(sum(x.effect*x.t<0)),
                        adjusted_below_005=int(sum(x.adjusted<.05)))
    df[['s3_row','group','gene','p','adjusted','recomputed_adjusted','absolute_gap']].rename(
        columns={'p':'s3_raw_p','adjusted':'s3_adjusted_p'}).to_csv(out/'gene_adjustments.csv',index=False)
    (out/'gene_audit.json').write_text(json.dumps(results,indent=2)+'\n')
    return df

def pathways():
    import statsmodels.api as sm
    net=pd.read_csv(verified('progeny.csv'))
    W=net.pivot(index='target',columns='source',values='weight').fillna(0.)
    assert W.shape==(5699,14) and len(net)==7000
    assert not set('MARC1 MARCH1 MARC2 MARCH2'.split())&set(W.index)
    results=[]
    genes=expression()
    coords=genes[['s3_row','group','gene','t']].merge(
        net.loc[net.source=='EGFR',['target','weight']],left_on='gene',right_on='target',validate='many_to_one')
    coords[['s3_row','group','gene','weight','t']].to_csv(out/'egfr_coordinates.csv',index=False)
    for group,frame in genes[['group','gene','t']].groupby('group'):
        x=frame.set_index('gene')
        weights=W.reindex(x.index,fill_value=0.)
        assert len(W.index.intersection(x.index))==5394 and np.count_nonzero(weights.values)==6651
        fit=sm.OLS(x.t,sm.add_constant(weights)).fit()
        q=fit.pvalues.iloc[1:]
        results.append(pd.DataFrame(dict(group=group,pathway=q.index,score=fit.tvalues.iloc[1:].values,p=q.values,
                         padj=multipletests(q,method='fdr_bh')[1])))
    pd.concat(results).to_csv(out/'pathways.csv',index=False)

def lists():
    clinical=clinical_rows()
    entries=[]
    for num,g in [(5,'Positive'),(6,'Low')]:
        got=Counter()
        for i,r in sheet(num):
            assert r['D'] in ('Sensitive','Resistant')
            got[r['B'],r['D']]+=1
            cols=sorted(set(r)-set('ABCD'),key=lambda s:(len(s),s))
            names=[r[c].strip() for c in cols if r[c].strip()]
            assert len(set(names))==len(names)>0 and 'NA' not in names
            entries.extend([g,r['B'],r['D'],i,pos,name] for pos,name in enumerate(names,1))
        expected=Counter()
        for r in clinical:
            if r['K']==g and r['AB']=='Yes' and r['Y']=='Pass':expected[r['B'],r['Q']]+=int(r['AA'])
        assert got==expected
    assert len(entries)==4932 and len({(r[0],r[3]) for r in entries})==46
    with (out/'lists.csv').open('w') as f:
        wr=csv.writer(f)
        wr.writerow(['group','patient','response','row','position','name'])
        wr.writerows(entries)

if __name__=='__main__':
    for name in sys.argv[1:]:
        {'clinical':clinical,'genes':expression,'lists':lists,'pathways':pathways}[name]()
        print('PASS',name)
