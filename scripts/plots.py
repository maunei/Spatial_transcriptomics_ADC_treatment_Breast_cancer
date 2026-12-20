# Codex | 2026-12-20 08:54 Montréal | Create original local comparison plots
import json,os,numpy as np,pandas as pd,matplotlib.pyplot as plt
from inputs import out,verified
from study import clinical_rows,expression
# Codex | 2026-12-20 09:10 Montréal | Read only the existing plot input
s8=pd.read_csv(out/'external_plot.csv')
assert s8['response to nac'].value_counts().to_dict()=={'pCR':18,'RD':8}
assert np.isfinite(s8.AREG).all() and s8.AREG.min()>=0
teal,red,navy,gray='#007a78','#c94a27','#19374a','#879da7'
plt.rcParams.update({'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,
'axes.spines.left':False,'axes.edgecolor':'#a8bcc0','xtick.color':navy,'ytick.color':navy,
'axes.labelcolor':navy,'text.color':navy,'axes.titlecolor':navy,'axes.titleweight':'bold','font.size':10.5})
def save(fig,name):
    fig.savefig(out/(name+'.png'),dpi=150,bbox_inches='tight',facecolor='white')
    plt.close(fig)
def grid(ax,along='y'):
    ax.set_axisbelow(True)
    ax.grid(axis=along,color='#dee9e9',lw=.7)
    ax.tick_params(length=0,pad=6)
reg=pd.DataFrame([dict(response=r['Q'],copy=r['V'],ratio=r['X']) for r in clinical_rows()])
reg[['copy','ratio']]=reg[['copy','ratio']].replace('NA',np.nan).astype(float)
genes=expression()
weights=pd.read_csv(verified('progeny.csv'))
clinical=json.loads((out/'clinical.json').read_text())

fig,axes=plt.subplots(1,3,figsize=(12,4.4),layout='constrained')
rng=np.random.default_rng(800)
for i,(title,col) in enumerate([('HER2 / CEP17 ratio','ratio'),('HER2 copy number','copy'),('Amphiregulin expression','AREG')]):
    ax=axes[i]
    df=reg if i<2 else s8
    key='response' if i<2 else 'response to nac'
    groups=['Sensitive','Resistant'] if i<2 else ['pCR','RD']
    vals=[df.loc[df[key]==k,col].dropna().to_numpy() for k in groups]
    if i==2:vals=[np.log2(1+x) for x in vals]
    grid(ax)
    p=clinical[col]['p'] if i<2 else json.loads((out/'s8.json').read_text())['p']
    ax.set_title(title+'\n'+('Figure 1C' if i<2 else 'Figure S8')+f'   ·   p = {p:.3f}',pad=14,fontsize=12)
    for j,(vec,color) in enumerate(zip(vals,[teal,red])):
        ax.boxplot(vec,positions=[j],showfliers=False,widths=.53,patch_artist=True,
          boxprops=dict(facecolor=color+'17',edgecolor=color),medianprops=dict(color=navy,lw=2),
          whiskerprops=dict(color=color),capprops=dict(color=color))
        ax.scatter(j+rng.uniform(-.17,.17,len(vec)),vec,c=color,s=33,zorder=4,edgecolors='white',lw=.55)
    ax.set_xticks([0,1],[f'{k}\n(n = {len(x)})' for k,x in zip(groups,vals)])
    if i==2:ax.set_ylabel('log₂ (1 + transcripts per million)')
    ax.set_xlim(-.55,1.55)
save(fig,'measurements')
groups=['Positive','Low']
fig,axes=plt.subplots(1,2,figsize=(11.5,6.2),layout='constrained')
for i,g in enumerate(groups):
    tab=pd.read_csv(out/'pathways.csv').query('group == @g').rename(columns={'pathway':'source'}).sort_values('score')
    ax=axes[i]
    grid(ax,'x')
    ax.axvline(0,color=gray,lw=1)
    for j,r in enumerate(tab.itertuples()):
        color=teal if r.score<0 else red
        ax.plot([0,r.score],[j,j],color=color,lw=1.6)
        ax.scatter(r.score,j,facecolor=color if r.padj<.05 else 'white',s=62,edgecolors=color,lw=1.4,zorder=3)
        ax.text(r.score+(.32 if r.score>=0 else -.32),j,f'{r.score:.2f}',ha='left' if r.score>=0 else 'right',va='center',fontsize=9)
    ax.set_yticks(np.arange(len(tab)),tab.source)
    ax.set_xlim(-6.7,9.25)
    ax.set_title('HER2-'+g.lower(),loc='left',pad=13)
    ax.set_xlabel('Pathway score, resistant minus sensitive')
fig.suptitle('Figure 5A   ·   Solid points have adjusted p below 0.05',fontsize=14,fontweight='bold')
save(fig,'pathways')
fig,axes=plt.subplots(1,2,figsize=(11.4,4.8),layout='constrained')
for ax,g in zip(axes,groups):
    tab=weights.merge(genes.loc[genes.group==g,['gene','t']],left_on='target',right_on='gene',validate='many_to_one')
    tab=tab[tab.source=='EGFR']
    a=tab[tab.target=='AREG'].iloc[0]
    grid(ax,'both')
    ax.axvline(0,color=gray,lw=1)
    ax.axhline(0,color=gray,lw=1)
    ax.scatter(tab.weight,tab.t,s=12,c=teal,alpha=.55,lw=0)
    ax.scatter(a.weight,a.t,s=65,c=red,edgecolors='white')
    ax.annotate(f'AREG   {a.t:.2f}',(a.weight,a.t),xytext=(12,10),textcoords='offset points',color=red,fontweight='bold')
    ax.set(title='HER2-'+g.lower(),xlabel='EGFR pathway weight',ylabel='Gene t statistic',xlim=(-6,14),ylim=(-5,5))
save(fig,'contributions')
fig,axes=plt.subplots(1,2,figsize=(12.5,6.4),layout='constrained')
labels=['AREG-EGFR','PSAP','PSAP-GPR37','PTN','PTN-SDC1','PTN-SDC2','PTN-SDC3','PTN-SDC4','VEGFA-FLT1','VEGFA-KDR','VEGFB-FLT1','PDGFA-PDGFRB','PDGFB-PDGFRA','PDGFC-PDGFRA']
for ax,g in zip(axes,groups):
    tab=pd.read_csv(out/(g+'_ranks.csv')).set_index('Name').loc[labels]
    grid(ax,'x')
    for j,r in enumerate(tab.itertuples()):
        ax.plot([r.Rank_sens,r.Rank_res],[j,j],c=gray,lw=1.6)
        ax.scatter(r.Rank_sens,j,c=teal,s=42,zorder=3)
        ax.scatter(r.Rank_res,j,c=red,s=42,marker='D',zorder=4)
    ax.set_yticks(range(len(tab)),tab.index)
    ax.set_xlim(-1,340)
    ax.invert_yaxis()
    ax.set_title('HER2-'+g.lower(),loc='left')
    ax.set_xlabel('Rank  ·  smaller numbers indicate greater prominence')
fig.suptitle('Selected interactions    ·    circles show sensitive, diamonds show resistant',fontsize=14,fontweight='bold')
save(fig,'ranks')
print('PASS plots')
