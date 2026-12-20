"""Vector artwork. Coordinates are in points from the top left of each figure."""
from pathlib import Path
import math
import numpy as np
import pandas as pd
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from io import BytesIO
from zipfile import ZipFile
import json
ROOT=Path(__file__).resolve().parent
# Read tables directly so there is no second editable copy of the input data.
earlier=ZipFile(ROOT.parent/'concise/Article_source.zip')
full=ZipFile(ROOT.parent/'manuscript/Additional_file_2.zip')
D='data'
A='study/analysis'
def read(base,stem):
    return pd.read_csv(BytesIO(earlier.read(f"{base}/{stem}.tsv")),sep='\t',keep_default_na=False)
def load(base,stem):
    return json.loads(earlier.read(f"{base}/{stem}.json"))
def revision(stem):
    return pd.read_csv(BytesIO(full.read(stem+'.csv')),keep_default_na=False)


F=ROOT/'figures'
F.mkdir(exist_ok=True)
fonts={'P':'IBMPlexSans_400Regular','B':'IBMPlexSans_700Bold','I':'IBMPlexSans_400Regular_Italic',
       'Title':'Lora_700Bold','Body':'LiberationSerif-Regular','BI':'LiberationSerif-Italic','BB':'LiberationSerif-Bold'}
for family,filename in fonts.items():
    fm.registerFont(TTFont(family,BytesIO(earlier.read('fonts/'+filename+'.ttf'))))
fm.registerFontFamily('Body',normal='Body',italic='BI',bold='BB',boldItalic='BI')
fm.registerFontFamily('P',normal='P',italic='I',bold='B',boldItalic='I')
W=510
heights=[0,280,364,412,402,178,356]
ink='#10263B'; slate='#405870'; muted='#537085'; pale='#EFF4F7'; rule='#C9D6DF'; white='#FFFFFF'
teal='#00776D'; sea='#0A9183'; lt='#DDF3EC'; gold='#AE4B16'; orange='#D96C28'; warm='#FCEADA'
blue='#215D9C'; cobalt='#346FB6'; sky='#E3EEFC'; purple='#70519C'; plum='#91406C'; pink='#F7ECF3'
def fmt(x):
    return f'{x:.2f}'.replace('-','−')
def scale(left,right,a,b):
    return lambda x:left+(right-left)*(x-a)/(b-a)
def text(x,y,s,size=7,col=ink,font='P',align='l'):
    # Every string remains editable in the PDF. Flag accidental edge clipping.
    s=str(s)
    x-=fm.stringWidth(s,font,size)*{'l':0,'r':1,'c':.5}[align]
    assert x>=-.2 and x+fm.stringWidth(s,font,size)<W+.3 and y<height+1,(x,y,s)
    c.setFont(font,size);c.setFillColor(HexColor(col));c.drawString(x,height-y,s)
def line(x,y,r,b,col=rule,w=.6,dash=None):
    c.setStrokeColor(HexColor(col)); c.setLineWidth(w);c.setDash(dash or [])
    c.line(x,height-y,r,height-b);c.setDash([])
def rect(x,y,w,h,fill=None,border=None,lw=.6):
    if fill: c.setFillColor(HexColor(fill))
    if border:c.setStrokeColor(HexColor(border));c.setLineWidth(lw)
    c.rect(x,height-y-h,w,h,stroke=int(bool(border)),fill=int(bool(fill)))
def mark(x,y,col,kind='dot',r=2.7,border=white):
    c.setStrokeColor(HexColor(border));c.setLineWidth(.6);c.setFillColor(HexColor(col))
    if kind=='dot':c.circle(x,height-y,r,fill=1,stroke=1)
    if kind=='square':rect(x-r,y-r,2*r,2*r,col,border)
    if kind=='diamond':
        p=c.beginPath();p.moveTo(x,height-y+1.23*r)
        for a,b in [(r,0),(0,1.23*r),(-r,0)]:p.lineTo(x+a,height-y-b)
        p.close();c.drawPath(p,fill=1,stroke=1)
def heading(x,y,letter,name):
    text(x,y,letter,9.3,ink,'B')
    text(x+13,y-.3,name,7.65,ink,'B')
def ci(fn,y,est,lo,hi,col,kind='dot',size=3):
    line(fn(lo),y,fn(hi),y,col,1.25)
    for a in [lo,hi]:line(fn(a),y-2.4,fn(a),y+2.4,col,.85)
    mark(fn(est),y,col,kind,size)
def arrow(x,y,r,b,col=muted):
    line(x,y,r,b,col,.8)
    for off in [-.5,.5]:
        angle=math.atan2(b-y,r-x)+off
        line(r,b,r-3.6*math.cos(angle),b-3.6*math.sin(angle),col,.8)
def fig1():
    # Keep the fragment denominator separate from the pair denominator.
    counts=read(D,'Fig1_4_flow').set_index('species')
    pos=read(D,'Fig3_positions').set_index('species')
    heading(2,10,'a','Eligibility of ortholog pairs')
    for x,label in [(240,'Gene pairs'),(371,'Human fragments'),(499,'Mouse fragments')]:
        text(x,10,label,6.7,slate,'B','r')
    line(2,17,508,17,slate,.75)
    for j,(label,n) in enumerate([('Unambiguous orthologs',15288),('ERVs in both neighborhoods',9678),('Matched sites in both species',9176)]):
        y=29+j*17
        if j==1:rect(2,y-11.4,506,17,lt)
        if j:arrow(9,y-12,9,y-3,teal)
        text(20,y,label,7,ink,'B' if j==1 else 'P')
        text(240,y,f'{n:,}',7.3,teal if j else ink,'B','r')
        for sp,x in [('h',371),('m',499)]:
            v=[0,counts.loc[sp].fragments_in_screen,pos.loc[sp].matched_positions][j]
            if j:
                rect(x-100,y-5.3,64,4.4,'#D6E4EA')
                rect(x-100,y-5.3,64*v/85000,4.4,teal if j==1 else cobalt)
            text(x,y,f'{int(v):,}' if j else '—',7,ink,'B' if j==1 else 'P','r')
    line(2,70,508,70)
    heading(2,86,'b','Chromatin around the orthologous gene starts')
    line(323,83,323,77,muted,1.2);text(329,85.5,'Other eligible ERV',6.6,slate)
    mark(417,82.5,gold,'diamond',2.6);text(424,85.5,'Marked ERV',6.6,ink,'B')
    peaks=read(D,'Fig1_3_peaks')
    fr=read(D,'Fig1_3_fragments')
    X=scale(69,500,-50000,50000)
    for i,sp in enumerate('hm'):
        base=103+84*i
        f=fr[fr.species==sp]
        tss=f.tss.iloc[0]
        text(4,base,['Human','Mouse'][i],7.3,ink,'B')
        text(44,base,['ZFP42','Zfp42'][i],7.3,teal,'I')
        text(500,base,['hg38','mm10'][i]+f'   /   {f.chrom.iloc[0]}    ·    start {tss:,} bp',6.6,slate,'P','r')
        for a in [-50000,-25000,0,25000,50000]:
            line(X(a),base+6,X(a),base+52,ink if not a else rule,.6,[2,1.8] if a else None)
        text(X(0),base,'Gene start',6.4,ink,'B','c')
        for j,(lab,col) in enumerate([('H3K27ac',sea),('H3K4me1',cobalt),('H3K4me3',purple)]):
            y=base+12+j*10
            text(4,y+2,lab,6.7,col,'B');line(69,y,500,y,'#D6E0E7',.5)
            for s in peaks[(peaks.species==sp)&(peaks.mark==lab)].itertuples():
                x=max(69,X(s.left-tss));r=min(500,X(s.right-tss))
                rect(x,y-3,r-x,6,col)
        y=base+44;line(69,y,500,y,muted)
        text(4,y+2,'ERV midpoint',6.6,slate)
        for s in f.itertuples():
            x=X(s.mid-tss)
            line(x,y-3.7,x,y+3.7,gold if s.marked else muted,1.2)
            if s.marked:
                mark(x,y,gold,'diamond',1.8 if not i else 3.2)
                if i or s.mid==f.loc[f.marked==1,'mid'].min():
                    label=s.name if i else 'MER39 × 2'
                    text(x if i else x+1.7,y+14,label,6.7,gold,'B','c')
    for a in [-50,-25,0,25,50]:
        x=X(a*1000)
        line(x,252,x,255,muted,.55)
        text(x,263,str(a).replace('-','−'),6.6,slate,'P','c')
    line(69,252,500,252,muted,.55)
    text(X(0),275,'Genomic offset from the annotated gene start (kb)',7,ink,'P','c')

def fig2():
    # Plot each exact discrete probability, with its own horizontal and vertical scales.
    null=read(D,'Fig1_null')
    for j,design in enumerate(['selected','expanded']):
        offset=2+j*262
        a=null[null.design==design];k=int(a.observed.iloc[0]);e=a.expected.iloc[0]
        heading(offset,10,'ab'[j],['Selected families','Expanded screen'][j])
        text(offset+242,10,f'{a.n.iloc[0]:,} pairs',6.8,slate,'P','r')
        lo,hi,top,xt,yt=[(0,32,.12,8,.04),(180,265,.05,20,.01)][j]
        X=scale(offset+26,offset+239,lo,hi)
        Y=scale(116,39,0,top)
        text(offset,27,'Probability (%)',6.45,slate)
        for b in np.arange(0,top+.001,yt):
            line(X(lo),Y(b),X(hi),Y(b),rule if b>0 else muted,.45)
            text(X(lo)-6,Y(b)+2.4,round(100*b),6.3,slate,'P','r')
        for b in range(lo,hi+1,xt):
            line(X(b),116,X(b),119,slate,.55)
            text(X(b),127,b,6.5,slate,'P','c')
        for r in a[(a['count']>=lo)&(a['count']<=hi)].itertuples():
            w=.88*(X(1)-X(0))
            rect(X(r.count)-w/2,Y(r.probability),w,116-Y(r.probability),['#91B0C7','#79C4B6'][j])
        for x,col,lab,side in [(k,gold,f'{k} observed','r' if not j else 'l'),(e,ink,f'{e:.2f} expected','l' if not j else 'r')]:
            line(X(x),36,X(x),116,col,1.05,[2,1.9] if x==e else None)
            align=side if not j else ('r' if x==k else 'l')
            if j==1 and x==e:align='r'
            text(X(x)+(-3 if align=='r' else 3),32,lab,6.8,col,'B',align)
            if x==k:mark(X(x),36,gold,'diamond',2.8)
        text((X(lo)+X(hi))/2,140,'Gene pairs positive in both species',6.8,ink,'P','c')
    line(254,3,254,140,rule,.5)
    line(2,151,508,151,rule,.7)
    heading(2,166,'c','Sensitivity of the expanded screen')
    text(506,166,'Conditional odds ratio and 95% confidence interval',6.75,slate,'P','r')
    data=read(D,'Fig2_models').set_index('model')
    same_frame=revision('figures/regional').set_index('name')
    data.loc['CUT&Tag H3K27ac']=same_frame.loc['CUT&Tag, Ac']
    assert data.loc['CUT&Tag H3K27ac','both']==347
    labels=[('main','50 kb · primary screen'),('window25','25 kb'),('window100','100 kb'),
            ('no_expression_conditioning','No expression adjustment'),('ac_without_me1_requirement','No H3K4me1 requirement'),
            ('nonoverlap','Nonoverlapping windows'),('without_ZFP42','Excluding ZFP42'),
            ('CUT&Tag H3K27ac','H3K27ac CUT&Tag'),('ChIP H3K27ac','H3K27ac ChIP')]
    for x,lab in [(3,'Analysis'),(145,'Pairs'),(187,'Observed'),(232,'Expected'),(503,'OR (95% CI)')]:
        text(x,182,lab,6.7,slate,'B','r' if x>3 else 'l')
    rect(2,188,506,16,lt)
    rect(2,300,506,32,sky)
    X=lambda v:scale(251,414,math.log(.87),math.log(3.05))(math.log(v))
    for tick in [1,1.25,1.5,2,2.5,3]:
        line(X(tick),187,X(tick),332,ink if tick==1 else '#BBCEDB',.8 if tick==1 else .45)
        text(X(tick),343,tick,6.5,slate,'P','c')
    for i,(id_,lab) in enumerate(labels):
        r=data.loc[id_];y=196+16*i
        col=teal if i==0 else (blue if i>=7 else slate)
        font='B' if i==0 else 'P'
        for x,txt in [(3,lab),(145,f'{int(r.N):,}'),(187,int(r.both)),(232,fmt(r.expected)),
                      (503,f'{fmt(float(r.OR))} ({fmt(r.lo95)}–{fmt(float(r.hi95))})')]:
            text(x,y+2.4,txt,6.9,ink if x<503 else col,font,'r' if x>3 else 'l')
        ci(X,y,float(r.OR),r.lo95,float(r.hi95),col,'diamond' if not i else ('square' if i>=7 else 'dot'),3.7 if not i else 2.8)
    text(332,357,'Conditional odds ratio (log scale)',6.7,ink,'P','c')

def fig4():
    heading(2,10,'a','Local controls at human ZFP42')
    p=read(D,'Fig1_3_peaks')
    s=p[(p.species=='h')&(p.mark=='H3K27ac')].iloc[0]
    f=read(D,'Fig1_3_fragments')
    g=f[(f.species=='h')&(f.marked==1)]
    X=lambda u:scale(83,497,23,31)((int(u)-s.tss)/1000)
    for x,label,col,kind in [(251,'ERV midpoint',teal,'dot'),(329,'Control',gold,'square'),(394,'H3K27ac maximum',ink,'diamond')]:
        if kind!='diamond':mark(x,7.5,col,kind,2.7)
        else:rect(x-1,4,2,7,col)
        text(x+6,10,label,6.6,slate)
    y=45
    for i,r in enumerate(g.itertuples()):
        x,u=X(r.mid),X(r.control)
        # One arc per match. In this example the two controls lie on opposite sides.
        c.setStrokeColor(HexColor(muted));c.setLineWidth(.9)
        c.setDash([2.4,1.3] if i else [])
        c.bezier(x,height-y,x,height-y+29,u,height-y+29,u,height-y)
        c.setDash([])
        mark(x,y,teal,'dot',3.3);mark(u,y,gold,'square',2.9)
        text((u+x)/2,20,'2 kb',6.5,slate,'P','c')
        for q in (x,u):line(q,y+4,q,77,muted,.55,[1.5,1.3])
    text(3,47,'Matched sites',6.6,slate)
    for lab,yy,col,l,r in [('H3K27ac',60,sea,X(s.left),X(s.right)),('H3K4me1',72,cobalt,83,497)]:
        text(3,yy+2,lab,6.7,col,'B');line(83,yy,497,yy)
        rect(l,yy-3.1,r-l,6.2,col)
    rect(X(s.max_left),54,X(s.max_right)-X(s.max_left),12,ink)
    line(83,81,497,81,slate,.5)
    for k in range(23,32):
        x=scale(83,497,23,31)(k)
        line(x,81,x,84,slate,.5);text(x,92,f'+{k}',6.4,slate,'P','c')
    text(3,91,'Offset (kb)',6.4,slate)
    line(2,101,508,101)
    heading(2,115,'b','Controls marked beside a marked ERV')
    heading(273,115,'c','Peak sharing within a marked pair')
    line(262,108,262,259)
    # Numbers underneath the curves make the conditional denominators explicit.
    d=read(D,'Fig3_distance')
    X=scale(74,233,2,5);Y=scale(199,131,0,80)
    for t in (0,20,40,60,80):
        line(52,Y(t),250,Y(t),rule if t else slate,.45)
        text(44,Y(t)+2,f'{t}%',6.5,slate,'P','r')
    for i,(sp,col,kind,name) in enumerate([('h',teal,'dot','Human'),('m',purple,'square','Mouse')]):
        dat=d[d.species==sp].sort_values('kb');prev=None
        y=229+14*i
        mark(6,y-2,col,kind,2.65);text(13,y,name,6.7,col,'B')
        for r in dat.itertuples():
            x=X(r.kb);a=Y(r.pct)
            if prev:line(*prev,x,a,col,1.25)
            prev=(x,a)
            text(x,y,f'{r.both:,}/{r.marked_ERV:,}',6.5,ink,'P','c')
            if i==0:text(x,212,f'{r.kb} kb',6.8,slate,'B','c')
        for r in dat.itertuples():mark(X(r.kb),Y(r.pct),col,kind,2.8)
    text(152,257,'Distance from the matched ERV midpoint',6.5,slate,'P','c')
    # Conditional denominator here is jointly marked positions, not all matches.
    peaks=read(D,'Fig3_positions').set_index('species')
    for j,(sp,lab,col) in enumerate([('h','Human',teal),('m','Mouse',purple)]):
        r=peaks.loc[sp]
        k=int(r.same_peak_in_each_mark)
        n=int(r.jointly_marked)
        y=137+47*j
        text(276,y,lab,7.15,col,'B')
        text(501,y,f'{k:,} of {n:,}   ·   {k/n:.1%}',7.3,col,'B','r')
        rect(276,y+6,225,9,rule)
        rect(276,y+6,225*k/n,9,col)
        text(276,y+26,f'Median H3K27ac peak width   {r.median_ac_width_bp/1000:.2f} kb',6.9,slate)
    line(276,221,501,221)
    text(276,235,'Numerator   ·   Same peaks at both positions',7.1,ink,'B')
    text(276,248,'Denominator   ·   ERV and control both marked',6.6,slate)
    line(2,267,508,267)
    heading(2,281,'d','Excess recurrence per 1,000 ortholog pairs')
    for x,label,col,kind in [(267,'ERV',teal,'dot'),(315,'Control',gold,'square'),(380,'Difference',purple,'diamond')]:
        mark(x,278.5,col,kind,2.9);text(x+7,281,label,6.6,col,'B')
    m=read(D,'Fig2_3_effects').set_index(['model','stat'])
    for x,lab,al in [(3,'Model','l'),(135,'ERV','r'),(175,'Control','r'),(239,'Site excess','c'),(362,'Paired difference','c'),(505,'Estimate (95% interval)','r')]:
        text(x,297,lab,6.45,slate,'B',al)
    rect(2,302,506,17,lt)
    X=scale(188,290,0,14);Y=scale(313,415,-2,4)
    for fn,ticks in [(X,[0,4,8,12]),(Y,[-2,0,2,4])]:
        for t in ticks:
            line(fn(t),302,fn(t),372,ink if fn==Y and t==0 else '#B8C9D1',.7 if fn==Y and t==0 else .5)
            text(fn(t),382,str(t).replace('-','−'),6.4,slate,'P','c')
    for i,(key,label) in enumerate([('original','Full adjustment'),('omit_activity','Omit local activity'),
                                     ('opportunities_only','Fragment counts only'),('localized','Near maxima, full model')]):
        y=311+i*17
        a1,a2,dd=[m.loc[(key,s)] for s in ('ERV','control','direct')]
        font='B' if i==0 else 'P'
        text(3,y+2.35,label,6.85,ink,font)
        line(X(a2.estimate),y,X(a1.estimate),y,muted,1.2)
        for t,col,kind,x in [(a1,teal,'dot',135),(a2,gold,'square',175)]:
            text(x,y+2.35,fmt(t.estimate),6.85,col,'B','r')
            mark(X(t.estimate),y,col,kind,2.7)
        ci(Y,y,dd.estimate,dd.low,dd.high,purple,'diamond',3.2)
        text(505,y+2.35,f'{fmt(dd.estimate)} ({fmt(dd.low)}, {fmt(dd.high)})',6.85,ink,font,'r')
    text(239,396,'Observed − expected',6.5,slate,'P','c')
    text(364,396,'ERV excess − control excess',6.5,slate,'P','c')

def fig6():
    heading(2,10,'a','Outgroup alignment of distal ERV fragments')
    d=read(D,'Fig1_4_flow').set_index('species')
    for i,(key,lab,col) in enumerate([('aligned_midpoint','Aligned midpoint',blue),('unresolved','Unresolved',rule),('short_gap_candidate','Short gap',orange)]):
        x=[3,112,198][i]
        rect(x,21,6,6,col);text(x+10,27,lab,6.6,slate)
    for i,sp in enumerate('hm'):
        r=d.loc[sp]; n=r.assigned_50kb
        y=46+i*44
        text(3,y,['Human to rhesus macaque','Mouse to rat'][i],7,ink,'B')
        text(258,y,f'{n:,} fragments',6.7,slate,'P','r')
        x=3
        for key,col in [('aligned_midpoint',blue),('unresolved',rule),('short_gap_candidate',orange)]:
            w=255*r[key]/n
            rect(x,y+5,w,13,col)
            if w>40:text(x+w/2,y+14.5,f'{r[key]:,}',6.65,white if col==blue else ink,'B','c')
            else:
                line(x+w/2,y+18,x+w/2,y+22,gold,.6)
                text(258,y+29,f'{r[key]:,} short gaps  ({100*r[key]/n:.1f}%)',6.6,gold,'B','r')
            x+=w
    line(3,130,258,130)
    for x,lab in [(3,'Ortholog pairs'),(165,'Human'),(212,'Mouse'),(257,'Both')]:
        text(x,143,lab,6.5,slate,'B','l' if x==3 else 'r')
    fl=load(A,'flank_model')
    for i,row in enumerate([['With a short-gap candidate',d.loc['h'].all_candidates_in_baseline,d.loc['m'].all_candidates_in_baseline,fl['N']],
                            ['Marked in the 158-pair subset',fl['H'],fl['M'],fl['both']]]):
        if i==1:rect(2,167,258,17,warm)
        for x,t in zip([3,165,212,257],row):
            text(x,159+19*i,f'{t:,}' if x!=3 else t,6.75,ink,'B' if x==257 else 'P','l' if x==3 else 'r')
    text(3,198,'Candidate counts use the 15,288-pair ortholog set.',6.5,slate)
    line(273,2,273,199)
    heading(288,10,'b','Power with the observed margins')
    for x,lab,col in [(289,'Independence',blue),(386,'Odds ratio of 2',purple)]:
        rect(x,21,6,6,col);text(x+10,27,lab,6.6,slate)
    X=scale(338,484,0,3);Y=scale(159,52,0,.60)
    p=read(D,'Fig4_power')
    rect(X(3)-22,40,44,119,warm)
    for t in [0,.2,.4,.6]:
        line(315,Y(t),506,Y(t),rule if t else muted,.5)
        text(310,Y(t)+2.1,f'{t:.0%}',6.45,slate,'P','r')
    for j in range(4):
        for i,col in enumerate([blue,purple]):
            prob=p.iloc[j,i+1]
            x=X(j)-7+14*i
            rect(x-6,Y(prob),12,159-Y(prob),col)
            if j<3:text(x+[-2.2,2.2][i],Y(prob)-3,f'{100*prob:.1f}',6.15,col,'B','c')
        text(X(j),170,j,6.65,ink,'B','c')
    text(X(3),54,'Reject',6.6,gold,'B','c')
    text(X(3),64,'at 3',6.6,gold,'B','c')
    text(X(3),115,'1.15%',7.0,purple,'B','c')
    text(X(3),125,'power',6.4,purple,'B','c')
    arrow(X(3),130,X(3)+7,Y(p.iloc[3,2])-2,purple)
    text(X(0),179,'Observed',6.2,slate,'B','c')
    text(407,197,'Gene pairs positive in both species',6.75,ink,'P','c')
    # Keep the two source species on the same percent scale. Returned flanks
    # are an alignment diagnostic. A return is not an inference of ancestry.
    line(2,208,508,208)
    heading(2,224,'c','Reciprocal return of both 150 bp flanks')
    rr=revision('history/comparisons')
    for j,col in enumerate((teal,blue)):
        x=3+j*263
        g=rr[rr.source==['hg38','mm10'][j]].set_index('target')
        text(x,244,['Human','Mouse'][j]+'   /   '+f'{g.loci.iloc[0]:,} source fragments',7.4,col,'B')
        text(x+239,244,'Returned',6.8,slate,'B','r')
        X=scale(x+58,x+186,0,100)
        labs=[['Rhesus','Marmoset','Mouse','Dog'],['Rat','Guinea pig','Human','Dog']][j]
        for i,k in enumerate([['rheMac10','calJac3','mm10','canFam3'],['rn6','cavPor3','hg38','canFam3']][j]):
            r=g.loc[k]
            y=260+i*20
            text(x,y+2.2,labs[i],7.2,ink)
            rect(X(0),y-3.5,X(100)-X(0),7,pale)
            rect(X(0),y-3.5,X(100*r.reciprocal/r.loci)-X(0),7,col)
            text(x+239,y+2.2,f'{r.reciprocal:,}',7.35,ink,'B','r')
        line(X(0),333,X(100),333,muted)
        for t in (0,25,50,75,100):
            line(X(t),333,X(t),336,muted)
            text(X(t),346,str(t)+'%',6.4,slate,'P','c')
    line(253,234,253,347)

def fig3():
    """Explain how a joint ERV call can involve only one exclusive preference."""
    heading(2,10,'a','How a gene pair enters the comparison')
    for x,label,col,k in [(318,'ERV',teal,'dot'),(361,'Control',gold,'square'),(420,'Unmarked',muted,'dot')]:
        mark(x,7.3,white if x==420 else col,k,3.2,muted if x==420 else white)
        text(x+7,10,label,7,ink)
    # The first and second examples both generate one ERV hit. Only the
    # first also has an exclusive ERV call in the other species.
    for j,(title,h,m,result) in enumerate([
        ('Both distinguish', (1,0),(1,0),'ERV hit only'),
        ('Only human distinguishes',(1,0),(1,1),'ERV hit only'),
        ('Neither distinguishes',(1,1),(1,1),'Both hits cancel')]):
        x=3+171*j
        if j:line(x-6,20,x-6,89)
        text(x+2,29,title,7.75,ink,'B')
        for q,(lab,bits) in enumerate([('Human',h),('Mouse',m)]):
            y=45+q*15
            text(x+2,y+2,lab,7,slate)
            line(x+50,y,x+144,y,'#b3c5cd',.75)
            for k,f in enumerate(bits):
                col=[teal,gold][k]
                mark(x+70+46*k,y,col if f else white,['dot','square'][k],4.15,col if f else muted)
        text(x+2,82,result,7.6,teal if j<2 else slate,'B')
    line(2,93,508,93)
    heading(2,109,'b','Observed / expected pairs')
    text(506,109,'9,176 matched ortholog pairs',7.2,slate,'P','r')
    cells=revision('revision/partition/cells')
    a,b,w,h=97,145,102,22.5
    text(a+2*w,124,'Mouse',7.3,ink,'B','c')
    line(a,128,a+w*4,128)
    text(4,140,'Human',7.25,ink,'B')
    labs=['Neither','Control only','ERV only','Both']
    for i,lab in enumerate(labs):
        text(a+w*(i+.5),140,lab,7.25,slate,'B','c')
        text(5,b+h*(i+.5)+2.5,lab,7.4,slate,'B')
    keys=['neither','control','ERV','both']
    for r in cells[cells.readout=='broad'].itertuples():
        i,j=keys.index(r.human),keys.index(r.mouse)
        # +1 adds a residual to the contrast, −1 subtracts it. A tie in
        # both species cancels algebraically even when the count is large.
        k=1 if (i,j) in [(2,2),(2,3),(3,2)] else -1 if (i,j) in [(1,1),(1,3),(3,1)] else 0
        x,y=a+w*j,b+h*i
        rect(x,y,w,h,[pale,lt,warm][k],white,1)
        text(x+w/2,y+h/2+2.75,f'{r.observed:,}  /  {r.expected:,.2f}',8.05,[ink,teal,gold][k],'B' if k else 'P','c')
    rect(a+w,b+h,2*w,2*h,None,purple,1.3)
    for x,lab,col,fg in [(4,'Added to D',lt,teal),(101,'Subtracted from D',warm,gold),(232,'Cancels or contributes zero',pale,slate),(404,'20 pairs',white,purple)]:
        rect(x,245,10,7,col,fg,.7)
        text(x+16,251.5,lab,7,fg,'B')
    line(2,261,508,261)
    heading(2,276,'c','Contributions to the difference per 1,000 pairs')
    text(506,276,'Estimate (95% interval)',7.1,slate,'B','r')
    v=revision('revision/partition/estimates').set_index(['readout','term'])
    X=scale(200,383,-2,4)
    rect(2,282,506,17,lt)
    for t in range(-2,5):
        line(X(t),282,X(t),397,ink if not t else '#bbcad4',.8 if not t else .46)
        text(X(t),408,str(t).replace('-','−'),6.6,slate,'P','c')
    parts=[('broad','D','Broad peaks · total',ink),('broad','both_informative','Both species distinguish sites',teal),
           ('broad','one_informative','One species distinguishes sites',purple),('broad','human_only','Human only',purple),
           ('broad','mouse_only','Mouse only',purple),('localized','D','Near acetylation maxima · total',blue),
           ('unshared','D','Shared peaks set aside · total',slate)]
    for i,(ep,t,lab,col) in enumerate(parts):
        y=290+16*i+(3 if i>=5 else 0)
        if i==5:line(2,y-9.5,508,y-9.5)
        r=v.loc[ep,t]
        font='B' if i in (0,1,2) else 'P'
        text(24 if i in (3,4) else 5,y+2.6,lab,7.55,col,font)
        ci(X,y,r.per1000,r.low,r.high,col,'diamond' if t=='D' else 'dot' if i<3 else 'square',3.3 if i<3 else 2.7)
        text(505,y+2.6,f'{fmt(r.per1000)}  ({fmt(r.low)}, {fmt(r.high)})',7.6,col,font,'r')
    line(13,328,13,354,purple,.6)
    for y in [338,354]:line(13,y,19,y,purple,.6)

def fig5():
    """Contrast the two populations with the change on common fragments."""
    d=revision('revision/cross/contrasts').query("frame != 'intersection'").set_index(['frame','scenario'])
    e=revision('revision/cross/paired_bands').set_index('scenario')
    heading(2,10,'a','Difference per 1,000 pairs')
    heading(285,10,'b','Rematched minus original per 1,000')
    line(275,2,275,174)
    for x,lab,col,kind in [(6,'Original (9,176)',teal,'dot'),(128,'Rematched (9,010)',gold,'square'),(290,'Identical fragments (8,786 pairs)',purple,'diamond')]:
        mark(x,25,col,kind,3.1)
        text(x+7,27.5,lab,7.2,col,'B')
    X=scale(86,258,-6,6)
    Y=scale(285,412,-6,6)
    for f in [X,Y]:
        for t in range(-6,7,2):
            line(f(t),35,f(t),152,ink if not t else rule,.85 if not t else .5)
            text(f(t),164,str(t).replace('-','−'),6.7,slate,'P','c')
    for i,(key,label) in enumerate([('discovery','Discovery'),('mouse_B6','B6 mouse'),('human_CT27_ChIP','Human ChIP'),('both','Both replaced')]):
        y=50+29*i
        if i:line(2,y-15,507,y-15,rule,.46)
        text(2,y+2.6,label,7.15,ink,'B')
        for j,k in enumerate(['original','rematch']):
            r=d.loc[k,key]
            ci(X,y-5.3+10.6*j,r.D,r.lo,r.hi,[teal,gold][j],['dot','square'][j],3.05)
        r=e.loc[key]
        ci(Y,y,r.rematch_minus_original,r.low,r.high,purple,'diamond',3.3)
        text(507,y+2.5,f'{fmt(r.rematch_minus_original)} ({fmt(r.low)}, {fmt(r.high)})',7.15,ink,'B','r')

def draw(pdf,number):
    # Reuse the same vector drawing commands in the manuscript and panels.
    global c,height
    c=pdf
    height=heights[number]
    [fig1,fig2,fig3,fig4,fig5,fig6][number-1]()

def export():
    for n,h in enumerate(heights[1:],1):
        p=canvas.Canvas(str(F/f'Figure_{n}.pdf'),pagesize=(W,h),invariant=True)
        p.setTitle(f'Figure {n} | Trophoblast chromatin')
        p.setAuthor('')
        draw(p,n)
        p.showPage()
        p.save()

if __name__=='__main__':
    export()
