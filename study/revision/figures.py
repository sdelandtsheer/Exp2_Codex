from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from pathlib import Path
import math,csv
out=Path('submission')
out.mkdir(exist_ok=True)
for nm,name in zip(['A','B'],['arial','arialbd']):
    pdfmetrics.registerFont(TTFont(nm,'C:/Windows/Fonts/'+name+'.ttf'))
def rows(file):
    with open(file,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter='\t' if file.endswith('tsv') else ','))
navy='#18314a';muted='#465f70';teal='#006c68';rust='#ad4826';line='#c6d6dc';lite='#edf4f6';white='#ffffff'
def init(n,height,title):
    global c,h
    h=height
    c=canvas.Canvas(str(out/f'Figure_{n}.pdf'),pagesize=(170*72/25.4,h),invariant=True,initialFontName='A')
    c.setTitle(title)
def txt(x,y,s,w=9,b=False,align='l',color=navy):
    c.setFont('B' if b else 'A',w);c.setFillColor(HexColor(color))
    dict(l=c.drawString,r=c.drawRightString,c=c.drawCentredString)[align](x,h-y,str(s))
def bar(x,y,w,d,col):
    c.setFillColor(HexColor(col));c.rect(x,h-y-d,w,d,stroke=0,fill=1)
def ln(x,y,X,Y,col=line,d=.6):
    c.setStrokeColor(HexColor(col));c.setLineWidth(d);c.line(x,h-y,X,h-Y)
def title(y,a,b):
    txt(8,y,a,12,True,color=teal);txt(26,y,b,11.3,True)
def num(x):return f'{float(x):.2f}'.replace('-','−')
def axis(l,r,a,b,y,Y,ticks,label,log=False):
    fun=math.log if log else float
    pos=lambda v:l+(r-l)*(fun(v)-fun(a))/(fun(b)-fun(a))
    for k in ticks:
        x=pos(k)
        ln(x,y,x,Y,muted if k==int(log) else line,.8 if k==int(log) else .42)
        txt(x,Y+12,str(k).replace('-','−'),8.1,align='c')
    ln(l,Y,r,Y,muted)
    txt((l+r)/2,Y+27,label,8.5,True,'c')
    return pos
def mark(x,y,col,sq=False):
    if sq:bar(x-2.8,y-2.8,5.6,5.6,col)
    else:c.setFillColor(HexColor(col));c.circle(x,h-y,3.2,stroke=0,fill=1)
def ci(mapper,y,row,keys,col=teal,sq=False,printto=None):
    v,l,u=[float(row[k]) for k in keys.split()]
    a,b=mapper(l),mapper(u)
    ln(a,y,b,y,col,1.35)
    for x in [a,b]:ln(x,y-2.5,x,y+2.5,col,1)
    mark(mapper(v),y,col,sq)
    if printto:txt(printto,y+3,f'{num(v)}  ({num(l)}, {num(u)})',8.4,False,'r',col)
def gene_flow():
    init(1,442,'Gene eligibility and conditional association')
    title(15,'A','Pairs retained at each step')
    r={d['stage']:int(d['both']) for d in rows('../extensions/attrition.tsv')}
    for i,(k,l) in enumerate(zip(['single','coding','autosomal','primary','matched'],['Unambiguous source pair','Protein coding in both species','Autosomal in both species','Eligible ERVs within 50 kb','Nearby controls in both species'])):
        y=36+i*21
        txt(9,y+3,l,9,k=='primary')
        bar(155,y-5,260,10,lite);bar(155,y-5,260*r[k]/r['single'],10,teal if i==3 else muted)
        txt(470,y+3,r[k],9,True,'r')
    ln(8,139,473,139)
    title(161,'B','Regional association across definitions')
    for x,l in [(9,'Analysis'),(134,'Pairs'),(174,'Joint'),(225,'Expected'),(375,'OR'),(470,'OR (95% limits)')]:
        if l!='OR':txt(x,182,l,8.5,True,'l' if x==9 else 'r',muted)
    data=rows('../final/figures/Figure2.tsv')
    pos=axis(240,365,.8,3,191,406,[1,1.5,2,2.5,3],'Odds ratio (log scale)',True)
    for i,(d,name) in enumerate(zip(data,['25 kb','50 kb','100 kb','Disjoint windows','Omit expression','Omit ZFP42','CUT&Tag, H3K27ac','ChIP, H3K27ac'])):
        y=202+i*25+(8 if i>=3 else 0)+(8 if i>=6 else 0)
        if i in (3,6):ln(9,y-16,470,y-16)
        col=teal if i==1 else navy
        txt(9,y+3,name,8.5,i==1,color=col)
        for x,v in [(134,d['N']),(174,d['both']),(225,num(d['expected']))]:txt(x,y+3,v,8.8,i==1,'r',col)
        ci(pos,y,d,'OR lo95 hi95',col,printto=470)
    c.save()
def breakdown():
    init(2,472,'Contributions to the matched difference')
    title(15,'A','Gene states in 9176 ortholog pairs')
    txt(470,15,'Observed / expected',8.5,False,'r',muted)
    txt(291,36,'Mouse',9,True,'c');ln(111,42,470,42)
    names=['Neither','Control only','ERV only','Both']
    txt(10,58,'Human',9,True)
    for j,k in enumerate(names):
        txt(155+90*j,58,k,8.5,True,'c')
        txt(10,85+35*j,k,9,True)
    cells=[d for d in rows('partition/cells.csv') if d['readout']=='broad']
    for i,d in enumerate(cells):
        a,b=divmod(i,4);x=155+90*b;y=82+35*a
        p=1 if (a,b) in [(2,2),(2,3),(3,2)] else -1 if (a,b) in [(1,1),(1,3),(3,1)] else 0
        bg=[lite,'#ceeae4','#f8e2d6'][p]
        bar(x-44,y-16,88,33,bg)
        txt(x,y+3,d['observed']+' / '+num(d['expected']),8.5,p!=0,'c',[navy,teal,rust][p])
    for x,s,col in [(12,'Added to D','#ceeae4'),(155,'Subtracted from D','#f8e2d6'),(325,'Zero coefficient',lite)]:
        bar(x,215,12,9,col);txt(x+17,223,s,8.7)
    ln(8,237,473,237);title(257,'B','Component contributions and alternative scoring')
    txt(10,276,'Comparison',8.5,True,color=muted)
    txt(470,276,'Estimate (95% interval)',8.5,True,'r',muted)
    pos=axis(173,353,-2.2,4,284,434,[-2,-1,0,1,2,3,4],'Difference per 1000 pairs')
    data={(d['readout'],d['term']):d for d in rows('partition/estimates.csv')}
    for i,(k,label) in enumerate(zip(['both_informative','human_only','mouse_only','D','D','D'],['Both distinguish sites','Only human distinguishes','Only mouse distinguishes','Broad total','Localized total','Shared peaks set aside'])):
        y=295+i*23+(7 if i>=3 else 0)+(6 if i>=4 else 0)
        if i in (3,4):ln(9,y-14,470,y-14)
        txt(9,y+3,label,8.9,i==3)
        ci(pos,y,data[(['broad']*4+['localized','unshared'])[i],k],'per1000 low high',teal if i<3 else navy if i==3 else rust,i>3,470)
    c.save()
def profiles():
    init(3,454,'Sensitivity to three-mark panels and control placement')
    title(16,'A','ERV excess minus nearby control excess')
    for x,l,col,s in [(12,'Original controls   (9176 pairs)',navy,False),(217,'Rematched controls   (9010 pairs)',rust,True)]:
        mark(x,36,col,s);txt(x+10,39,l,9,True,color=col)
    data=rows('cross/contrasts.csv')
    pos=axis(120,356,-6,6,56,210,[-6,-4,-2,0,2,4,6],'D per 1000 pairs')
    labs=['Discovery','B6 mouse','CT27 ChIP, human','Both replacements']
    for i,l in enumerate(labs):
        y=75+i*38;txt(9,y+3,l,9,True)
        if i:ln(8,y-19,470,y-19)
        for j in [0,1]: ci(pos,y-7+j*14,data[i+4*j],'D lo hi',[navy,rust][j],bool(j),470)
    ln(8,252,472,252)
    title(273,'B','Change with rematching at identical fragments')
    txt(9,293,'Rematched minus original   (8786 pairs)',9,True,color=teal)
    txt(470,293,'Change (95% interval)',8.5,True,'r',muted)
    pos=axis(120,356,-6,6,307,418,[-6,-4,-2,0,2,4,6],'Change in D per 1000 pairs')
    for i,d in enumerate(rows('cross/paired_bands.csv')):
        y=320+i*28
        txt(9,y+3,labs[i],9,True)
        ci(pos,y,d,'rematch_minus_original low high',teal,False,470)
    c.save()
def history():
    init(4,403,'Resolution of the evolutionary comparison')
    title(16,'A','Gene pairs with evidence from sister genomes')
    r={d['stage']:int(d['both']) for d in rows('../extensions/attrition.tsv')}
    for i,(k,s) in enumerate(zip(['primary','resolved','short_gap_candidate'],['Bilateral opportunities','Classified on both sides','Short gaps on both sides'])):
        x=9+158*i
        txt(x,47,r[k],17,True,color=teal)
        txt(x,64,s,8.7,True)
        bar(x,73,145,5,lite);bar(x,73,145*r[k]/r['primary'],5,teal)
    ln(8,96,472,96)
    title(117,'B','Fragments with reciprocal mapping of both flanks')
    txt(9,138,'Source to comparison',8.6,True,color=muted)
    txt(255,138,'Share of source fragments',8.6,True,'c',muted)
    txt(469,138,'Returned / tested',8.6,True,'r',muted)
    for i,d in enumerate(rows('../history/comparisons.tsv')):
        y=161+i*25+(13 if i>=4 else 0)
        a,b=int(d['reciprocal']),int(d['loci'])
        x=146
        txt(9,y+3,('Human' if i<4 else 'Mouse')+' to '+['rhesus','marmoset','mouse','dog','rat','guinea pig','human','dog'][i],8.9)
        bar(x,y-5,208,10,lite);bar(x,y-5,208*a/b,10,teal if i<4 else navy)
        txt(469,y+3,f'{a} / {b}',8.9,True,'r')
        if i==4:ln(8,y-19,470,y-19)
    for i in range(5):txt(x+i*52,379,f'{25*i}%',8,False,'c',muted)
    ln(x,365,x+208,365,muted)
    for i in range(5):ln(x+i*52,365,x+i*52,369,muted)
    c.save()
if __name__=='__main__':
    gene_flow();breakdown();profiles();history()

