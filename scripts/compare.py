# Codex | 2026-12-20 08:51 Montréal | Read-only checks against transcribed paper targets
# Codex | 2026-12-20 09:05 Montréal | Check the full selection, direction and patient sensitivity
import json,sys
import numpy as np,pandas as pd
from inputs import out
def load(name):
    return json.loads((out/(name+'.json')).read_text())
def clinical(c):
    assert c['ratio']['n']==c['copy']['n']==[9,6]
    assert c['all']['paired']==5 and c['eligible']['paired']==3
    assert c['Positive']['responders']==7 and c['Low']['responders']==4
    assert c['Positive']['possible_medians']['only_progression']==[23.,23.]
    return [round(c[k]['p'],3)==p for k,p in [('ratio',.776),('copy',.607)]]
def ranked(group):
    tab=pd.read_csv(out/(group+'_ranks.csv'))
    assert tab.Name.is_unique and not tab.isna().any().any()
    assert len(tab)=={'Positive':439,'Low':405}[group]
    assert np.array_equal(tab.Delta,tab.Rank_sens-tab.Rank_res)
    chosen=(tab.Delta>0)&(tab.Score_res<.05)&(tab.Score_sens>=.05)
    assert np.array_equal(chosen,tab.selected)
    return tab[chosen].Name.tolist()
def run():
    s8=load('s8')
    assert (s8['pCR'],s8['RD'])==(18,8)
    comparison={'Figure_1C':clinical(load('clinical')),'Figure_S8':round(s8['p'],2)==.33}
    curves=load('curve_agreement')
    assert set(curves)=={'Positive','Low'}
    for g,r in curves.items():
        assert r['max_drop_time_error_months']<=.11 and r['max_height_error']<=.02 and r['max_mark_time_error_months']<=.11
    gene=load('gene_audit')
    assert set(gene)=={'Positive','Low'}
    assert all(r['rows']==18085 and not r['opposite_sign'] and not r['above_tolerance'] for r in gene.values())
    pathways=pd.read_csv(out/'pathways.csv')
    assert pathways.groupby('group').size().to_dict()=={'Positive':14,'Low':14}
    assert len(pathways)==28 and not pathways.duplicated(['group','pathway']).any()
    assert np.isfinite(pathways[['score','p','padj']]).all().all() and pathways.padj.between(0,1).all()
    # Transcribed legend names. Never supplied to the aggregation or estimation stages.
    pos=set('AREG-EGFR PSAP PSAP-GPR37 PTN PTN-SDC1 PTN-SDC2 PTN-SDC3 PTN-SDC4'.split())
    left=set('C3-C3AR1 CCL COMPLEMENT CSF CSF1-CSF1R GDF GDF15-TGFBR2 MIF-CD74_CD44 MIF-CD74_CXCR4 PDGFB-PDGFRA PDGFC-PDGFRA PTN PTN-SDC4'.split())
    right=set('CXCL GALECTIN LGALS9-CD44 MDK-SDC2 MIF-ACKR3 PDGFA-PDGFRB SPP1 VEGF VEGFA-FLT1 VEGFA-KDR VEGFB-FLT1 WNT'.split())
    for group,target,k in [('Positive',pos,8),('Low',left|right,25)]:
        names=ranked(group)
        subset=set(names[:k])
        comparison[group]=dict(selected=len(names),highlighted=k,matched=len(target&subset),
                               paper_only=sorted(target-subset),rerun_only=sorted(subset-target))
        if group=='Low':comparison[group]['both_panels']=set(names[:13])==left and set(names[13:25])==right
    comparison['omissions']={}
    vascular='VEGFA-FLT1 VEGFA-KDR VEGFB-FLT1 PDGFA-PDGFRB PDGFB-PDGFRA PDGFC-PDGFRA'.split()
    for g,n,stable,areg in [('Positive',8,5,5),('Low',5,3,0)]:
        primary=pd.read_csv(out/(g+'_ranks.csv')).set_index('Name')
        assert ((1 if g=='Low' else -1)*primary.loc[vascular,'Delta']>0).all()
        summary=pd.read_csv(out/(g+'_stability.csv')).set_index('Name')
        runs=pd.read_csv(out/(g+'_omissions.csv'))
        assert summary.index.equals(primary.index) and summary.primary.equals(primary.selected)
        assert summary.omissions.eq(n).all() and summary.qualifies.between(0,n).all()
        assert runs.omission.tolist()==list(range(1,n+1)) and (runs.retained<=runs.selected).all()
        assert runs.selected.sum()==summary.qualifies.sum()
        q=summary.loc[summary.primary,'qualifies']
        assert runs.retained.sum()==q.sum() and (q==n).sum()==stable
        assert summary.loc['AREG-EGFR','qualifies']==areg
        comparison['omissions'][g]=dict(runs=n,always=int((q==n).sum()),areg=int(summary.loc['AREG-EGFR','qualifies']),
                                         retained_range=[int(runs.retained.min()),int(runs.retained.max())])
    path=out/'comparison.json' 
    path.write_text(json.dumps(comparison,indent=2)+'\n')
    print(path.read_text())
    assert all(comparison['Figure_1C']) and comparison['Figure_S8']
    assert comparison['Positive']['paper_only']==['PSAP','PSAP-GPR37'] and comparison['Low']['both_panels']
    assert comparison['Positive']['rerun_only']==['EGF','GAS6-MERTK']
    assert (comparison['Positive']['selected'],comparison['Low']['selected'])==(11,25)
    print('PASS comparison checks, including the recorded partial match')


def tie_check():
    changes={}
    for g in ['Positive','Low']:
        a,b=[pd.read_csv(out/f'{g}_{key}.csv').set_index('Name') for key in ('ranks','alphabetical')]
        assert a.index.is_unique and b.index.is_unique and set(a.index)==set(b.index)
        b=b.loc[a.index]
        primary=set(a[a.selected].index)
        alternate=set(b[b.selected].index)
        changes[g]=dict(primary=len(primary),alphabetical=len(alternate),common=len(primary&alternate),
                        lost=sorted(primary-alternate),gained=sorted(alternate-primary),
                        changed_ranks=int(((a.Rank_res!=b.Rank_res)|(a.Rank_sens!=b.Rank_sens)).sum()))
    (out/'tie_sensitivity.json').write_text(json.dumps(changes,indent=2)+'\n')
if __name__=='__main__':
    tie_check()
    run()
