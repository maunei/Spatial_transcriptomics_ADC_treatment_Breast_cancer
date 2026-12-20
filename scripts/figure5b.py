# Codex | 2026-12-20 18:45 Montréal | Compare the labelled points only after the S3 calculation.
"""Read-only visual checks of Park et al. Figure 5B and a labelled redraw."""
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from inputs import out

# Native article page 10 raster, 1820 x 2491. Panel starts at (1155, 0).
# Measurements in the unscaled 665 x 582 crop, zero-based from upper left.
# Readings approximate. The near-touching DUSP4 pair cannot be assigned uniquely
# by eye. CDKN1B is covered by the text box. Do not treat either as an exact dot.
DOTS = {
    'ATP8A1': (186, 101), 'EXOC1': (169, 125), 'AREG': (335, 100),
    'GEM': (365, 68.5), 'LYAR': (371, 109), 'DUSP5': (457, 126),
    'FOSL1': (448, 206), 'MMP1': (448, 279), 'DUSP6': (598, 299),
    'CCND1': (362, 444),
}
REGIONS = {'DUSP4': (417, 428, 302, 306), 'CDKN1B': (68, 157, 482, 508)}
# Offsets for the rerun labels only. They never move the underlying observations.
OFFSETS = {'ATP8A1':(-10,17),'EXOC1':(-43,2),'AREG':(-36,12),'GEM':(9,6),
           'LYAR':(12,-8),'DUSP5':(10,-7),'FOSL1':(11,6),'MMP1':(11,8),
           'DUSP6':(-46,-15),'DUSP4':(3,-22),'CCND1':(-9,-22),'CDKN1B':(8,-14)}

def xval(x):
    return -5 + (x-67.5)*15/(518.7-67.5)

def yval(y):
    return 4 - (y-64.7)*8/(500.1-64.7)

def run():
    tab = pd.read_csv(out/'egfr_coordinates.csv')
    z = tab.loc[tab.group=='Positive'].set_index('gene')
    assert z.index.is_unique and set(OFFSETS)==set(DOTS)|set(REGIONS)
    records = []
    for name in OFFSETS:
        row = z.loc[name]
        if name in DOTS:
            x, y = DOTS[name]
            x1 = x2 = x
            y1 = y2 = y
            kind = 'dot'
        else:
            x1, x2, y1, y2 = REGIONS[name]
            kind = 'adjacent dots' if name=='DUSP4' else 'label box'
        xl, xh, yl, yh = xval(x1), xval(x2), yval(y2), yval(y1)
        dx = max(xl-row.weight, row.weight-xh, 0.)
        dy = max(yl-row.t, row.t-yh, 0.)
        records.append(dict(gene=name, reference=kind, s3_row=row.s3_row,
                            plot_x_low=xl, plot_x_high=xh, plot_y_low=yl, plot_y_high=yh,
                            progeny_weight=row.weight, s3_t=row.t,
                            x_gap=dx, y_gap=dy, within_tolerance=max(dx,dy)<=.10))
    checks = pd.DataFrame(records)
    checks.to_csv(out/'figure5b.csv', index=False)
    # Codex | 2026-12-20 18:52 Montréal | Report resolved dots separately.
    path = out/'comparison.json'
    summary = json.loads(path.read_text())
    dots = checks[checks.reference=='dot']
    regions = checks[checks.reference!='dot']
    summary['Figure_5B'] = dict(
        tolerance_per_axis=0.10, readable_dots=len(dots),
        matching_dots=int(dots.within_tolerance.sum()),
        max_dot_gap=float(dots[['x_gap','y_gap']].max().max()),
        unresolved_points=dict(zip(regions.gene, regions.reference)),
        regions_consistent=bool(regions.within_tolerance.all()))
    path.write_text(json.dumps(summary, indent=2)+'\n')
    assert checks.within_tolerance.all(), 'Check figure5b.csv for visual discrepancies'
    print('Figure 5B visual check\n',checks[['gene','reference','x_gap','y_gap','within_tolerance']])
    fig, ax = plt.subplots(figsize=(8.3,7.05),layout='constrained')
    ax.set_axisbelow(True)
    ax.grid(color='#e3ecee',lw=.8)
    ax.axhline(0,color='#506070',ls=':',lw=1.2)
    ax.axvline(0,color='#506070',ls=':',lw=1.2)
    ax.scatter(z.weight,z.t,s=27,c=np.where(z.weight*z.t>0,'#bd1835','#2066a1'),
               alpha=.93,edgecolors='#162b3d',lw=.48)
    for gene,offset in OFFSETS.items():
        row=z.loc[gene]
        colour='#9c1327' if row.weight*row.t>0 else '#12578c'
        ax.annotate(gene,(row.weight,row.t),xytext=offset,textcoords='offset points',
                    fontsize=10.5,ha='center' if gene in ('ATP8A1','CCND1') else 'left',
                    bbox=dict(boxstyle='round,pad=.21',fc='#fff1a0' if gene=='AREG' else 'white',ec=colour,lw=.7),
                    color=colour,arrowprops=dict(arrowstyle='-',lw=.75,color=colour,shrinkB=3))
    ax.set(xlim=(-5.5,13.65),ylim=(-4.65,4.65),xticks=[-5,0,5,10],yticks=[-4,-2,0,2,4])
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,labelsize=11)
    ax.set_title('EGFR  ·  HER2-positive',fontsize=16,weight='bold',color='#19374a',pad=10)
    ax.set_xlabel('PROGENy weight',fontsize=12)
    ax.set_ylabel('Gene t statistic from Table S3',fontsize=12)
    fig.savefig(out/'figure5b.png',dpi=165,facecolor='white')
    plt.close(fig)

if __name__=='__main__':
    run()
