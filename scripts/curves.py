# Codex | 2026-12-20 08:47 Montréal | Figure 1B, graphical reconstruction only
import json
import matplotlib.pyplot as plt
import numpy as np
from study import clinical_rows,km
from inputs import out

# Visual readings of Figure 1B in months, survival fractions after drops, and censor marks.
# Precision is intentionally limited. These comparators are never used to fit times.
published={
 'Positive':([2.8,5.7,18.3,23.0,42.7,45.8],[.875,.75,.60,.45,.225,0],[11.6,30.5]),
 'Low':([2.1,5.1,5.5,13.4,47.2],[.8,.6,.4,.2,0],[])}
def curve(obs):
    assert len(set(t for t,_ in obs))==len(obs)
    times,levels,ticks,heights=[0],[1.],[],[]
    for i,(t,event) in enumerate(sorted(obs)):
        if event:
            times.append(t)
            levels.append(levels[-1]*(1-1/(len(obs)-i)))
        else:
            ticks.append(t)
            heights.append(levels[-1])
    return times,levels,ticks,heights

def run():
    s=clinical_rows()
    summary={}
    fig,axes=plt.subplots(1,2,figsize=(11,4),sharey=True,layout='constrained')
    for g,col in [('Positive','#b54b23'),('Low','#057a76')]:
        people={r['B']:(float(r['J']),r['I']) for r in s if r['K']==g}
        for i,ax in enumerate(axes):
            obs=[(t,int(reason=='Progressive disease' or (i==1 and reason=='Pneumonitis'))) for t,reason in people.values()]
            times,levels,marks,heights=curve(obs)
            med=km(*zip(*obs))
            ax.step(times,levels,where='post',label=f'HER2-{g.lower()}  ·  {med[0]:.2f} months',color=col,lw=2)
            ax.scatter(marks,heights,marker='+',color=col,s=105,linewidths=2,zorder=3)
            if i==0:
                t,v,c=published[g]
                def deviation(x,y):
                    if len(x)!=len(y):return None
                    return max((abs(a-b) for a,b in zip(x,y)),default=0)
                summary[g]=dict(drops=len(t),marks=len(c),first_crossing=med[0],
                     max_drop_time_error_months=deviation(times[1:],t),
                     max_height_error=deviation(levels[1:],v),max_mark_time_error_months=deviation(marks,c))
    for ax,title in zip(axes,['Progression listed as reason for stopping','Also count the pneumonitis stop as an event']):
        ax.set(xlim=(-1,49),ylim=(-.025,1.035),xticks=range(0,49,12),xlabel='Months',title=title)
        ax.axhline(.5,ls=':',color='#748897',lw=1)
        ax.spines[['top','right']].set_visible(False)
        ax.legend(loc='upper right',frameon=False,fontsize=9)
    axes[0].set_ylabel('Estimated progression-free fraction')
    fig.suptitle('Censoring scenarios using Table S1    ·    + marks censoring',fontweight='bold')
    fig.savefig(out/'survival_scenarios.png',dpi=145)
    plt.close(fig)
    (out/'curve_agreement.json').write_text(json.dumps(summary,indent=2)+'\n')
    print('PASS curves')
if __name__=='__main__':run()
