#!/usr/bin/env python3
# Codex | 2026-12-20 14:56 Montréal | Regenerate the README diagram with Python and librsvg
from pathlib import Path
from html import escape
import subprocess
from workflow import label

root = Path(__file__).resolve().parents[1]
out = root/'figures'
out.mkdir(exist_ok=True)
ink, muted, blue, teal = '#102f44', '#405e73', '#225a9d', '#006d66'
sv = ['''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1440 1030" width="1440" height="1030" role="img" aria-labelledby="title desc">
<!-- Codex | 2026-12-20 14:56 Montréal -->
<title id="title">Analysis of resistance to trastuzumab deruxtecan</title>
<desc id="desc">After step 00 the table route runs 01, 02 and 05. Step 02 enables 03 and 04. Step 06 compares the outputs. Step 07 stages slides for 08, 09 and 10. Pilot 10 also works alone after 00.</desc>
<defs><marker id="arrow" orient="auto" markerWidth="8" markerHeight="8" refX="7" refY="4"><path d="M0 1L7 4L0 7Z" fill="#70879a"/></marker></defs>
<g font-family="DejaVu Sans,sans-serif">''']
def rect(x,y,w,h,bg,r=14,stroke='none'):
    sv.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{r}" fill="{bg}" stroke="{stroke}" stroke-width="1.5"/>')
def text(x,y,s,size=21,color=ink,weight=400):
    sv.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{weight}">{escape(s)}</text>')
def arrow(d):
    sv.append(f'<path d="{d}" fill="none" stroke="#70879a" stroke-width="3" stroke-linejoin="round" marker-end="url(#arrow)"/>')
assert (root/"jobs"/(label(0)+".sbatch")).exists()
seen={0}
def card(i,x,y,w,h,title,lines,col=blue):
    assert (root/'jobs'/(label(i)+'.sbatch')).exists() and i not in seen
    seen.add(i)
    rect(x,y,w,h,'white',12,'#c6d6df')
    rect(x+16,y+15,49,34,col,8)
    text(x+25,y+39,f'{i:02}',21,'white',700)
    text(x+79,y+40,title,24,ink,700)
    for j,s in enumerate(lines):
        text(x+20,y+78+j*32,s,21,muted)
rect(0,0,1440,1030,'#ffffff',0)
text(36,53,'Reproducing the T-DXd breast cancer study',38,ink,700)
text(38,89,'Read each branch from left to right. Numbers match the Slurm job files.',23,muted)
rect(36,116,1368,68,ink)
rect(54,132,50,36,'#ffffff',8)
text(63,158,'00',22,ink,700)
text(124,159,'Start here',25,'white',700)
text(304,159,'Install Python and test the workflow. Each job retrieves its inputs.',23,'#e6f2fb')
rect(36,204,1368,431,'#ecf3fc',20)
text(60,246,'A   /   Tables and external cohort',28,blue,700)
text(925,244,'Clinical route ends at step 01.',22,blue)
card(1,60,270,488,97,'Clinical outcomes',['Table S1  ·  Amplification and survival'])
card(2,60,390,488,100,'R and pathway weights',['PROGENy  ·  500 targets per pathway'])
card(5,60,514,488,97,'External expression',['GSE163882  ·  Compare response groups'])
card(3,612,329,359,100,'Pathway scores',['Table S3  ·  Gene statistics'])
card(4,612,454,359,100,'Interaction ranks',['Tables S1, S4 and S5'])
card(6,1042,270,337,341,'Compare',[
    'Clinical and external', 'tests  ·  S2 arithmetic', '', 'Pathway scores vs. 5A', 'and interaction ranks', '', 'Four diagnostic plots', 'and comparison tables'])
arrow('M548 310 H1028')
arrow('M548 439 H578 V379 H600')
arrow('M548 439 H578 V504 H600')
arrow('M971 379 H1028')
arrow('M971 504 H1028')
arrow('M548 580 H1028')
rect(36,655,1368,298,'#e7f5f1',20)
text(60,697,'B   /   Spatial data',28,teal,700)
text(467,696,'The pilot can also run after 00 using only B01 and its reference.',22,teal)
card(7,60,727,377,201,'Stage archives',[
    '16 slides  ·  304.2 GB', 'Verify selected members.', '', 'Downloads require opt-in.'],teal)
for i,y,title,detail in [(8,725,'Count grids','16 slides  ·  Compare both cutoffs'),
                         (9,798,'Image registration','9 slides  ·  Check bin locations'),
                         (10,871,'B01 pilot','GSE176078  ·  Mixtures and distance')]:
    rect(499,y,880,59,'white',12,'#bfdad5')
    rect(515,y+12,49,35,teal,8)
    text(524,y+37,f'{i:02}',21,'white',700)
    text(579,y+38,title,23,ink,700)
    text(891,y+38,detail,21,muted)
    arrow(f'M437 827 H465 V{y+30} H487')
    assert (root/'jobs'/(label(i)+'.sbatch')).exists()
    seen.add(i)
text(39,998,'Limit',23,'#914119',700)
text(127,998,'Specimen assignments and reviewed fragment boundaries are needed for spatial response tests.',22,muted)
assert seen==set(range(11))
sv.append('</g></svg>')
svg=out/'fig_workflow.svg'
svg.write_text('\n'.join(sv)+'\n')
subprocess.run(['rsvg-convert','-w','2160','-o',str(out/'fig_workflow.png'),str(svg)],check=True)
