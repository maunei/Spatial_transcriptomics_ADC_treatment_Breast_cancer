# Codex | 2026-12-20 08:51 Montréal | Read-only checks against transcribed paper targets
# Codex | 2026-12-20 09:05 Montréal | Check the full selection, direction and patient sensitivity
import json,sys
import numpy as np,pandas as pd
from inputs import out
# Codex | 2026-12-20 14:57 Montréal | Compare only after the models have run.
def published_checks(pathways):
    from math import erfc, sqrt
    from study import sheet
    rows=dict(sheet(3))
    assert [rows[13][k] for k in 'ABCDEF']==['Stratum','beta','SE_robust','p_robust','SE_MD','p_MD']
    wald=[]
    for i in (14,15):
        r=rows[i]
        for label,se,p in [('robust','C','D'),('small sample','E','F')]:
            z=abs(float(r['B'])/float(r[se]))
            value=erfc(z/sqrt(2))
            wald.append(dict(stratum=r['A'],method=label,beta=float(r['B']),se=float(r[se]),
                             table_p=float(r[p]),computed_p=value))
    assert len(wald)==4 and all(round(r['computed_p'],3)==r['table_p'] for r in wald)
    pd.DataFrame(wald).to_csv(out/'staining_wald.csv',index=False)

    # Figure 5A, PDF p. 10. The 1140 x 565 upper-left crop of the native
    # 1820 x 2491 image has the same origin. Read x from zero, without scaling.
    # Allow 0.1 units for visual reading. Treat printed NKkB as NFkB.
    # For each panel record axis ticks as (pixel x, value), then the plotted
    # names and x centres from top to bottom. VEF in the left panel is taken
    # as VEGF, the remaining member of the 14-pathway model.
    panels={
        'Positive':([(163.5,-3),(406.5,6)],
           'PI3K EGFR MAPK Trail WNT TNFa Estrogen NFkB p53 VEGF Hypoxia TGFb Androgen JAK-STAT',
           [410.5,364,336,299,294,252.5,250,234,213,205,199.5,196.5,195.5,112.5]),
        'Low':([(697,-2),(972.5,8)],
           'TGFb JAK-STAT Estrogen EGFR TNFa MAPK p53 WNT VEGF Hypoxia Androgen NFkB PI3K Trail',
           [961.5,955,863,859,839.5,818,810,809.5,805,788.5,754.5,743,694.5,658.5])}
    results=[]
    for group,(ticks,labels,centres) in panels.items():
        (a,u),(b,v)=ticks
        scores=pathways[pathways.group==group].set_index('pathway').score
        assert len(centres)==14 and set(scores.index)==set(labels.split())
        for n,(label,x) in enumerate(zip(labels.split(),centres),1):
            estimate=u+(x-a)*(v-u)/(b-a)
            results.append(dict(group=group,pathway=label,plot_order=n,x_pixel=x,
                                plot_estimate=estimate,rerun=scores[label],
                                absolute_gap=abs(scores[label]-estimate)))
    pd.DataFrame(results).to_csv(out/'figure5a.csv',index=False)
    # Record discrepancies without altering any scores or fitting to the plot.
    gap=max(x['absolute_gap'] for x in results)
    order={}
    for group in panels:
        values=[r['rerun'] for r in results if r['group']==group]
        order[group]=values==sorted(values,reverse=True)
    print('Figure 5A largest gap to an approximate plot reading',gap)
    assert all(order.values()) and gap<=0.1, 'Check Figure 5A order and approximate plot agreement'
    return {'Table_S2':dict(wald_tests=wald,matched_to_three_decimals=len(wald)),
            'Figure_5A':dict(dots=len(results),order_matches=order,source='visual estimates',
                             max_absolute_gap=float(gap),reading_tolerance=0.1)}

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
    comparison.update(published_checks(pathways))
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
