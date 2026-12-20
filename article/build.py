"""Render ten main pages and the nine-page technical appendix from Markdown.

Run from anywhere inside a complete checkout. Inputs are the two checked-in
archives read by charts.py. Nothing is downloaded or run from either archive.
"""
import re, html
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.colors import HexColor
from reportlab.pdfgen import canvas
from reportlab.platypus import Paragraph
from reportlab.pdfbase import pdfmetrics as fm
import charts as art
from charts import ink,slate,muted,rule,teal,white,pale,lt,W,ROOT,fmt,revision
PW,PH=A4
L=(PW-W)/2
gap=18
col=(W-gap)/2
file=ROOT/'Trophoblast_Chromatin.pdf'
main=(ROOT/'Manuscript.md').read_text(encoding='utf-8').strip().split('<!-- next -->')
extra=(ROOT/'Supplement.md').read_text(encoding='utf-8').strip().split('<!-- next -->')
assert (len(main),len(extra))==(10,9)
title=main[0].strip().splitlines()[0][2:]
refs=[(int(i),t,u) for i,t,u in re.findall(r'(?m)^(\d+)\. \[(.*?)\]\((https:[^ ]+?)\)$',main[-1])]
assert len(refs)==36
pages=['Abstract and introduction','Results   /   Regional recurrence','Results   /   Positional specificity',
       'Results   /   Spatial resolution','Results   /   Matched controls and assays','Results   /   Interpretation and ancestry',
       'Discussion','Methods   /   Study design','Methods   /   Inference and declarations','References']
appendix=['Source comparison','Regional sensitivity','Gene states and spatial dependence','Calibration and matching',
          'Balance and insertion history','Mapping, data sources and contacts','Decomposition and control selection',
          'Assay substitutions','Odds ratios and calibration']
def mark(s):
    # The same Markdown drives the readable source and every caption.
    s=html.escape(s,quote=False)
    s=re.sub(r'\[([^\]]+)\]\((https?://[^)]+)\)',r'<a href="\2" color="'+teal+r'">\1</a>',s)
    s=re.sub(r'\*\*(.*?)\*\*',r'<b>\1</b>',s)
    s=re.sub(r'\*(.*?)\*',r'<i>\1</i>',s)
    def numbers(m):
        return '<super>'+','.join('<a href="#r'+z.strip()+'" color="'+teal+'">'+z.strip()+'</a>' for z in m[1].split(','))+'</super>'
    s=re.sub(r' \[([0-9, ]+)\]',numbers,s)
    s=re.sub(r'([NHMOΣ])_s\b',r'\1<sub>s</sub>',s)
    s=re.sub(r'\br([ECBXY]{2})\b',r'r<sub>\1</sub>',s)
    s=re.sub(r'([0-9]) (kb|bp)\b',r'\1&#160;\2',s)
    s=s.replace('Fig. ','Fig.&#160;').replace('Table S','Table&#160;S')
    return s
def para(s,x,y,w,font='Body',size=10.6,lead=13.1,color=ink,paint=True):
    p=Paragraph(mark(s),ParagraphStyle('text',fontName=font,textColor=HexColor(color),
        fontSize=size,leading=lead,allowWidows=0,allowOrphans=0,spaceBefore=0,spaceAfter=0,splitLongWords=0))
    _,h=p.wrap(w,5000)
    if paint:p.drawOn(c,L+x,PH-y-h)
    return y+h
def label(x,y,t,size=8,font='B',color=ink,right=False):
    width=fm.stringWidth(t,font,size)
    assert (x-width>=-.15 if right else x+width<W+.15),(t,width)
    c.setFillColor(HexColor(color));c.setFont(font,size)
    (c.drawRightString if right else c.drawString)(L+x,PH-y,t)
def box(x,y,w,h,cl):
    c.setFillColor(HexColor(cl));c.rect(L+x,PH-y-h,w,h,fill=1,stroke=0)
def line(y,color=rule,width=.58):
    c.setStrokeColor(HexColor(color));c.setLineWidth(width);c.line(L,PH-y,L+W,PH-y)
def go(x,y,w,h,target):
    c.linkRect('',target,(L+x,PH-y-h,L+x+w,PH-y),relative=0,thickness=0)
def start(n):
    supp=n>10
    sect=pages[n-1] if not supp else appendix[n-11]
    key=f'p{n}'
    c.bookmarkPage(key)
    c.addOutlineEntry(sect if not supp else 'S'+str(n-10)+'   '+sect,key,level=0)
    label(0,27,'TECHNICAL SUPPLEMENT' if supp else 'COMPARATIVE GENOMICS',8.4,'B',teal)
    label(114,27,'/    '+('Research manuscript' if n==1 else sect),8,'P',slate)
    label(W,27,'20 December 2026',8,'P',slate,True)
    line(35,ink,.88)
    line(803)
    label(0,817,'Trophoblast chromatin   /   Human and mouse',7.9,'P',slate)
    label(281,817,'Article',7.6,'B',teal);go(277,806,34,15,'p1')
    label(317,817,'References',7.6,'B',teal);go(313,806,48,15,'p10')
    label(366,817,'Supplement',7.6,'B',teal);go(362,806,54,15,'p11')
    label(W,817,'S'+str(n-10)+'   /   S9' if supp else str(n)+'   /   10',8.25,'B',ink,True)
def titleline(s,y,fs=15):
    label(0,y+fs,s,fs,'Title')
    return y+fs+10
def blocks(s):
    return [v.strip() for v in s.strip().split('\n\n') if v.strip()]
def columns(s,y,sz,ld,sp=5.6):
    ends=[]
    for j,part in enumerate(s.split('<!-- col -->')):
        x=j*(col+gap)
        yy=y
        for k,t in enumerate(blocks(part)):
            if t.startswith('### '):
                yy+=4 if k else 0
                yy=para(t[4:],x,yy,col,'B',sz+.1,ld+.6,teal)+3.6
            elif t.startswith('> '):
                box(x,yy,col,ld+11,pale)
                yy=para(t[2:],x+9,yy+4,col-12,'Body',sz+.4,ld+3,teal)+sp+5
            else:
                yy=para(t,x,yy,col,'Body',sz,ld)+sp
        ends.append(yy-sp)
    print('  Column ends',*(round(v,1) for v in ends))
    return max(ends)
def picture(n,y,cap):
    line(y,muted,.55)
    y+=9
    h=art.heights[n]
    c.saveState();c.translate(L,PH-y-h)
    art.draw(c,n)
    c.restoreState()
    y+=h+5
    line(y)
    return para(cap,0,y+6,W,'P',8.25,10.45,slate)
def grid(rows,y,size=8.5,dy=17,focus=None):
    # Set column widths from actual glyphs including minus signs and decimals.
    widths=[max(fm.stringWidth(s,'B',size) for s in a)+12 for a in zip(*rows)]
    assert sum(widths)<=W,(widths,rows[0])
    extra=(W-sum(widths))/len(widths)
    for i,row in enumerate(rows):
        assert len(row)==len(widths)
        box(0,y,W,dy,ink if not i else lt if focus==i else pale if i%2 else white)
        x=0
        for j,s in enumerate(row):
            width=widths[j]+extra
            right=j>0 and (i==0 or bool(re.match('^[+−0-9∞—-]',s))) and not s.endswith('Rik')
            if i==0:
                right=j>0 and bool(re.match('^[+−0-9∞—-]',rows[1][j]))
            label(x+width-6 if right else x+6,y+(dy+size*.7)/2,s,size,'B' if not i or focus==i else 'P',white if not i else teal if focus==i else ink,right)
            x+=width
        y+=dy
    line(y)
    return y
def core_tables(n):
    if n==1:
        data=revision('revision/match/estimates')
        ans=[['Control comparison','Pairs','ERV excess','Control excess','D','95% interval'],
             ['Original near','9,176','4.09','2.37','1.72','−0.11 to 3.56']]
        for lab,co,a in [('Rematched near','wide','near'),('Same side only','same_side','near'),('Original passing calipers','old_caliper','original'),('Common, near','common','near'),('Common, far','common','far')]:
            t=data[(data.cohort==co)&(data.adjustment=='full')&(data.endpoint=='broad')].set_index('metric')
            v=t.loc['D_'+a]
            ans.append([lab,f'{int(v.N):,}',fmt(t.loc['R_ERV'].estimate),fmt(t.loc['R_'+a].estimate),fmt(v.estimate),fmt(v.lower)+' to '+fmt(v.upper)])
    else:
        ans=[['Panel','Human','Mouse','Joint','Expected','Excess per 1,000','OR (95% limits)']]
        for lab,v in zip(['Discovery','B6 mouse','CT27 ChIP','Both'],revision('revision/cross/regional_OR').itertuples()):
            ans.append([lab,f'{v.H:,}',f'{v.M:,}',str(v.both),fmt(v.expected),fmt(v.R),fmt(v.OR)+' ('+fmt(v.lo95)+'–'+fmt(v.hi95)+')'])
    return ans
def first(s):
    a,b=s.split('## Introduction')
    parts=title.split(' extends ')
    label(0,69,parts[0],24,'Title')
    label(0,99,'extends '+parts[1],24,'Title')
    label(0,121,'ABSTRACT',8.1,'B',teal)
    y=128
    for t in blocks(a)[2:]:
        y=para(t,0,y,W,'Body',10.48,12.5,teal if t.startswith('**') else ink)+3.5
    y=titleline('Introduction',y+5,14.4)
    return columns(b,y,10.3,12.6)
def body(n):
    s=main[n-1]
    if n<=6:
        s,cap=re.split(r'\[Figure \d+\]\(figures/Figure_\d+.pdf\)',s)
    if n==5:
        s,t1,t2=re.split(r'<!-- table[12] -->',s)
    if n in [7,9]:
        s,wide=s.split('<!-- wide -->')
    if n==1:
        y=first(s)
    else:
        head,s=s.strip().split('\n',1)
        y=titleline(head[3:],47,15.5)
        if n==7:
            lead,s=s.strip().split('\n\n',1)
            y=para(lead,0,y,W,'Body',11.5,14.5,teal)+12
        sizes={2:(10.25,12.65),3:(10.85,14.05),4:(10.3,12.85),5:(10.05,12.15),6:(10.4,12.8),7:(10.4,12.95),8:(10.85,14.05),9:(10.18,12.38)}
        y=columns(s,y,*sizes[n])
    if n==5:
        for i,t in enumerate([t1,t2],1):
            legend,stored=blocks(t)
            # Guard against drift between the GitHub-readable tables and the
            # PDF values recomputed directly from the archived estimates.
            rows=[[v.strip() for v in a.strip('|').split('|')] for a in stored.splitlines()]
            assert rows[:1]+rows[2:]==core_tables(i)
            y=para(legend,0,y+9,W,'P',8.15,10.15,slate)+5
            y=grid(core_tables(i),y,7.85,13.45,1)
    if n<=6:
        y=picture(n,y+13,cap.strip())
    if n==7:
        line(y+11);y=para(wide.strip(),0,y+20,W,'Body',11.25,14.35,teal)
    if n==9:
        line(y+9)
        for t in blocks(wide):
            if t.startswith('### '):
                label(0,y+25,t[4:],10.5,'B',teal);y+=30
            else:
                y=para(t,0,y,W,'Body',9.55,11.45)+5
    return y
def bibliography():
    y=titleline('References',47,16)
    label(W,y-10,'Select an entry to open its source',8.25,'P',slate,True)
    for n,t,u in refs:
        c.bookmarkHorizontalAbsolute('r'+str(n),PH-y+15)
        label(0,y+7.5,str(n),8.35,'B',teal)
        z=para(t,19,y,W-19,'P',8.45,10.45,ink)
        c.linkURL(u,(L,PH-z,L+W,PH-y),relative=0,thickness=0)
        y=z+2.55
    return y
def appendix_page(index):
    y=49
    fs,ld,sp,step=layout[index]
    for i,t in enumerate(blocks(extra[index-1])):
        if t.startswith('# '):
            y=titleline(t[2:],y,18)+5
        elif t.startswith('## '):
            y=titleline(t[3:],y+(7 if i else 0),13.3)
        elif t.startswith('### '):
            y=para(t[4:],0,y+(6 if i else 0),W,'B',10.65,13.2,teal)+5
        elif t.startswith('|'):
            rows=[[v.strip() for v in a.strip('|').split('|')] for a in t.splitlines() if not a.startswith('|---')]
            y=grid(rows,y+1,8.65,step,1 if rows[0][0] in ("Comparison","Profile") else None)+sp+2
        elif t.startswith('> '):
            y=para(t[2:],0,y,W,'P',8.85,11.5,slate)+sp
        elif t.startswith('q(1'):
            box(0,y,W,24,pale)
            label(142,y+16,t,11.1,'Body',teal)
            y+=24+sp
        else:
            y=para(t,0,y,W,'Body',fs,ld)+sp
    if index==1:
        line(y+8)
        label(0,y+26,'Supplementary material',10.7,'B',teal)
        for k,name in enumerate(appendix):
            x=174*(k//3)
            z=y+45+(k%3)*16
            label(x,z,'S'+str(k+1),8.6,'B',teal)
            label(x+17,z,name,8.0,'P',ink)
            go(x,z-10,161,13,'p'+str(11+k))
        y+=94
    return y-sp
layout={i:(11.1,14.7,6.6,18.3) for i in range(1,10)}
layout.update({1:(11.2,15,7,19),2:(11.1,14.7,6.6,18.3),3:(11.25,15.2,8,19.5),
               4:(11.1,15,7,19),6:(11.25,15,7,18.3),8:(11.05,14.5,6.1,17.4),9:(11.1,15.2,7,20)})
def render():
    global c
    c=canvas.Canvas(str(file),pagesize=A4,invariant=True)
    c.setTitle(title); c.setSubject('Comparative genomics of human and mouse trophoblast stem cells')
    c.setAuthor('');c.setKeywords('trophoblast, endogenous retrovirus, comparative genomics, orthologs, chromatin, enhancer')
    c.showOutline()
    ends=[]
    for n in range(1,20):
        start(n)
        y=body(n) if n<10 else bibliography() if n==10 else appendix_page(n-10)
        print(f'{n:2d} ends at {y:.1f} (limit 793)')
        ends.append(y)
        c.showPage()
    c.save()
    assert max(ends)<793, 'Rebalance overfull pages before export.'
if __name__=='__main__':
    art.export()
    render()
