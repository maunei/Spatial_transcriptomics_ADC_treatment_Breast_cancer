#!/usr/bin/env python3
# Codex | 2026-12-20 18:47 Montréal | Regenerate the README diagram with Python and librsvg
from pathlib import Path
from html import escape
import subprocess
from workflow import label

root = Path(__file__).resolve().parents[1]
out = root/'figures'
out.mkdir(exist_ok=True)
ink, muted, blue, teal = '#102f44', '#405e73', '#225a9d', '#006d66'
sv = ['''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1440 1200" width="1440" height="1200" role="img" aria-labelledby="title desc">
<!-- Codex | 2026-12-20 18:47 Montréal -->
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
# Codex | 2026-12-20 18:47 Montréal | Job names and origin of each input
seen=set()
purple='#694789'
orange='#904309'
def job(i):
    path='jobs/'+label(i)+'.sbatch'
    assert (root/path).is_file() and i not in seen
    seen.add(i)
    return path

def card(i,x,y,w,h,heading,lines,col=blue):
    rect(x,y,w,h,'#ffffff',12,'#c2d3dd')
    rect(x+16,y+14,48,33,col,7)
    text(x+25,y+38,f'{i:02}',20,'white',700)
    text(x+78,y+39,heading,23,ink,700)
    text(x+18,y+78,job(i),21,col,700)
    for n,s in enumerate(lines):
        text(x+18,y+112+n*32,s,21,muted)
rect(0,0,1440,1200,'white',0)
text(36,52,'Reproducing the T-DXd breast cancer study',38,ink,700)
text(38,92,'Measurements and references',23,blue,700)
text(493,92,'Published model outputs',23,purple,700)
text(975,92,'Checks against the paper',23,orange,700)
rect(36,119,1368,75,ink)
text(60,166,job(0),25,'#ffffff',700)
text(470,165,'Install Python and run tests. Each job retrieves its own inputs.',23,'#e6f2fb')
rect(36,217,1368,546,'#edf3fa',20)
text(60,263,'A   /   Tables and external cohort',28,blue,700)
text(1014,262,'Clinical route stops at 01.',22,blue)
card(1,60,287,442,135,'Clinical outcomes',['S1  ·  Amplification and survival'])
card(2,60,443,442,135,'R and pathway weights',['PROGENy  ·  500 targets per pathway'])
card(5,60,599,442,135,'External expression',['GSE163882  ·  Response groups'])
card(3,561,341,388,152,'Pathway scores',['S3  ·  Published gene statistics','Fit 14 pathways per group'],purple)
card(4,561,523,388,152,'Interaction ranks',['S4 and S5  ·  Ordered lists','Check list counts against S1'],purple)
card(6,1006,287,373,447,'Compare',['Clinical and external tests','Figures 1C and S8'],orange)
for yy in [470,597]:
    sv.append(f'<path d="M1027 {yy} H1356" stroke="#b9c8cf" stroke-width="2" stroke-dasharray="6 5"/>')
for yy,s in [(508,'S2  ·  Model arithmetic'),(543,'5A  ·  Pathway dots'),(577,'5B  ·  Labelled genes'),(634,'5D and 6A  ·  Highlighted'),(666,'interaction names'),(707,'Save checks and plots')]:
    text(1024,yy,s,21,muted)
for path in ['M502 313 H991','M502 511 H530 V417 H546','M502 511 H530 V599 H546',
             'M949 417 H991','M949 599 H991','M502 703 H991']:
    arrow(path)
rect(36,784,1368,339,'#e5f4f0',20)
text(60,828,'B   /   Spatial measurements',28,teal,700)
text(643,827,'The B01 pilot can also run directly after step 00.',22,teal)
card(7,60,854,415,246,'Zenodo archives',['16 tissue slides  ·  304.2 GB','Gene counts, bin locations','and tissue images','','Download requires opt-in.'],teal)
for i,y,title,detail in [(8,854,'Count grids','16 slides  ·  Compare count thresholds'),
                         (9,938,'Image registration','9 slides  ·  Check coordinates'),
                         (10,1022,'B01 pilot','Cell fractions and vessel distances')]:
    rect(539,y,840,78,'white',12,'#badbd2')
    rect(554,y+10,48,34,teal,7)
    text(563,y+34,f'{i:02}',20,'white',700)
    text(616,y+33,title,22,ink,700)
    text(616,y+64,job(i),20,teal,700)
    text(928,y+44,detail,20,muted)
    arrow(f'M475 975 H505 V{y+39} H525')
text(41,1170,'Limit',23,orange,700)
text(132,1170,'The spatial pilot does not supply the gene statistics or the ranked lists in branch A.',22,muted)
assert seen==set(range(11))
sv.append('</g></svg>')
svg=out/'fig_workflow.svg'
svg.write_text('\n'.join(sv)+'\n')
subprocess.run(['rsvg-convert','-w','2160','-o',str(out/'fig_workflow.png'),str(svg)],check=True)
