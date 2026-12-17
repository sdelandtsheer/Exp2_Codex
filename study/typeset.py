"""Typeset the paper and supplement with embedded fonts and vector charts."""
from pathlib import Path
import math,json,html,os,sys,shutil,re
import pandas as pd,numpy as np
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import Paragraph
import pymupdf as fitz
P=Path('final')
F=P/'figures';F.mkdir(exist_ok=True)
A=Path('audit/analysis')
def read(k):return pd.read_csv(k,sep='\t',keep_default_na=False)
def js(k):return json.loads(Path(k).read_text(encoding='utf-8'))
def save(df,name):df.to_csv(F/(name+'.tsv'),sep='\t',index=False)
B=Path(os.environ.get('WINDIR','C:/Windows'))/'Fonts'
for k,n in [('Serif','georgia'),('B','georgiab'),('Sans','arial'),('Strong','arialbd'),('I','georgiai')]:fm.registerFont(TTFont(k,str(B/(n+'.ttf'))))
fm.registerFontFamily('Serif',normal='Serif',bold='B',italic='I')
W,H=A4;L=54;R=W-L;D=R-L
ink='#172F40';teal='#006E68';blue='#285982';ochre='#A54925';grey='#455D66';pale='#E9F4F2';rule='#C3D0D3'
def begin(name):
    global C,N,doc,md,alltables,figures,bottoms
    doc=name;N=0;md=[];figures=[];alltables=[];bottoms=[]
    C=canvas.Canvas(str(P/(name+'.tmp')),pagesize=A4,pageCompression=1)
    C.setTitle(title if name=='Manuscript' else 'Technical supplement | '+title)
    C.setAuthor('');C.setSubject('Comparative analysis of trophoblast chromatin')
def txt(x,y,s,size=10,font='Sans',color=ink,align='left',limit=None):
    s=str(s)
    if limit is not None and fm.stringWidth(s,font,size)>limit:print('WIDE',N,s,round(fm.stringWidth(s,font,size),1),limit)
    C.setFillColor(HexColor(color));C.setFont(font,size)
    {'left':C.drawString,'right':C.drawRightString,'center':C.drawCentredString}[align](x,H-y,s)
def line(x,y,x1,y1,color=rule,w=.6):
    C.setStrokeColor(HexColor(color));C.setLineWidth(w);C.line(x,H-y,x1,H-y1)
def box(x,y,w,h,color):
    C.setFillColor(HexColor(color));C.rect(x,H-y-h,w,h,stroke=0,fill=1)
def dot(x,y,r=3,col=teal):
    C.setFillColor(HexColor(col));C.circle(x,H-y,r,fill=1,stroke=0)
def block(s,x,y,width,sz=10.6,leading=15.3,font='Serif',color=ink):
    style=ParagraphStyle('text',fontName=font,fontSize=sz,leading=leading,textColor=HexColor(color),spaceBefore=0,spaceAfter=0,splitLongWords=0)
    z=Paragraph(html.escape(s).replace('**',''),style)
    _,h=z.wrap(width,1000);z.drawOn(C,x,H-y-h)
    return y+h
def page(section,head=''):
    global N,Y
    if N:bottoms.append(round(Y));C.showPage()
    N+=1;Y=63
    C.bookmarkPage('page'+str(N));C.addOutlineEntry(head or section,'page'+str(N))
    txt(L,34,'TROPHOBLAST CHROMATIN     /     '+('RESEARCH ARTICLE' if doc=='Manuscript' else 'SUPPLEMENTARY MATERIAL'),8.3,'Strong',teal)
    txt(R,34,section.upper(),8.3,'Strong',grey,'right')
    line(L,44,R,44,teal,1.1);line(L,801,R,801)
    txt(L,817,'Human and mouse trophoblast stem cells',8.5,'Sans',grey)
    txt(R,817,('S' if doc!='Manuscript' else '')+str(N),9,'Strong',ink,'right')
    if head:
        Y=block(head,L,Y,D,18.3,23,'B')+13
        md.append('## '+head)
def h(s):
    global Y
    Y+=6;Y=block(s,L,Y,D,12.1,15,'Strong',teal)+6
    md.append('### '+s)
def p(s,sz=11.2,lead=16.95,space=10,font='Serif',col=ink):
    global Y
    md.append(s);Y=block(s,L,Y,D,sz,lead,font,col)+space
def caption(s):
    p(s,9.6,13.2,12,'Sans',grey)
def table(headers,rows,widths,sz=9.2,step=22,left=(0,)):
    global Y
    w=np.array(widths)*D/sum(widths)
    md.append('| '+' | '.join(headers)+' |\n|'+'---|'*len(headers)+'\n'+'\n'.join('| '+' | '.join(map(str,row))+' |' for row in rows))
    alltables.append((N,headers,rows))
    for j,row in enumerate([headers]+list(rows)):
        if j==0 or j%2==0:box(L,Y,D,step,ink if not j else '#F0F5F5')
        x=L
        for i,item in enumerate(row):
            a=i in left
            txt(x+6 if a else x+w[i]-6,Y+step*.5+sz*.34,item,sz,'Sans' if j else 'Strong',ink if j else '#FFFFFF','left' if a else 'right',w[i]-10)
            x+=w[i]
        Y+=step
    line(L,Y,R,Y);Y+=9
def fig(i,start):
    global Y
    figures.append((i,N,start,Y))
    Y+=9
    md.append('[Figure '+str(i)+'](figures/Figure'+str(i)+'.pdf)')
def finish():
    bottoms.append(round(Y))
    print(doc,'page bottoms',bottoms,flush=True)
    C.save()
    tmp=P/(doc+'.tmp')
    with fitz.open(tmp,filetype='pdf') as pdf:
        for i,n,t,b in figures:
            target=F/('Figure'+str(i)+'.pdf')
            with fitz.open() as out:
                pg=out.new_page(width=D+14,height=b-t+10)
                pg.show_pdf_page(pg.rect,pdf,n-1,clip=fitz.Rect(L-7,t-5,R+7,b+5))
                out.save(target,garbage=4,deflate=True)
    tmp.replace(P/(doc+'.pdf'))
    (P/(doc.lower()+'.md')).write_text('\n\n'.join(md)+'\n',encoding='utf-8')
    for j,(n,keys,rows) in enumerate(alltables,1):save(pd.DataFrame(rows,columns=keys),doc+'_table'+str(j))
def interval(x,a,b,y,color=teal):
    line(x(a),y,x(b),y,color,1.65)
    for k in [a,b]:line(x(k),y-3,x(k),y+3,color,1.1)
def ticks(x,vals,y,height,ref):
    for k in vals:
        line(x(k),y,x(k),y+height,grey if k==ref else rule,.9 if k==ref else .4)
        txt(x(k),y+height+13,str(k).replace('-','−'),8.6,'Sans',grey,'center')
title='Recurrence of ERV-associated chromatin near orthologous genes in human and mouse trophoblast stem cells'

def article():
    global Y
    begin('Manuscript')
    page('Comparative genomics')
    md.append('# '+title)
    Y=block(title,L,70,D,24,31,'B')+13
    txt(L,Y+8,'EXPLORATORY REANALYSIS     /     PUBLIC PROCESSED DATA',8.8,'Strong',teal)
    Y+=23
    h('Abstract')
    abstract=[
    'Background. Endogenous retroviral (ERV) fragments can carry enhancer-like chromatin in trophoblast. When human and mouse orthologs both lie near marked fragments, recurrence could reflect conserved activity of the surrounding region. We asked how much recurrence remains after accounting for the opportunity to observe it, and whether it is greater at ERVs than at neighboring nonrepeat sites.',
    'Methods. We reconstructed a published comparison of selected repeat families. We then assigned distal ERV fragment midpoints to the nearest coding start in each genome and scored three histone marks in trophoblast stem cells. We conditioned overlap on both species’ fragment counts, nonrepeat activity and expression categories. Paired resampling kept overlapping neighborhoods together.',
    'Results. We recovered all 12 published gene pairs. In the broader 50 kb screen, 254 of 9,678 eligible pairs carried marked ERVs in both species, compared with 216.67 expected (conditional odds ratio 1.62, 95% interval 1.29–2.02). Among 9,176 matched pairs, the excess over expectation was 4.09 per 1,000 for ERVs and 2.37 for controls. The difference was 1.72 (95% bootstrap interval −0.11 to 3.56). Over 98% of jointly marked position pairs in each species shared both activating peaks. Restricting calls to narrow signal maxima reduced the estimated difference to 0.54 (−0.45 to 1.54). Only 158 gene pairs met a two-sided short-gap criterion.',
    'Conclusions. Marked ERVs recur near orthologous genes more often than the regional model predicts. Limited spatial resolution and uncertain ancestry prevent attribution to preferential or independent ERV recruitment.']
    assert 200<=len(' '.join(abstract).split())<=300
    for s in abstract:p(s,11.65,17.4,11)
    line(L,Y+5,R,Y+5);Y+=18
    caption('Keywords    Trophoblast stem cells  ·  Endogenous retroviruses  ·  Orthology  ·  CUT&Tag  ·  Regulatory evolution')
    page('Introduction','What would recurrent recruitment predict?')
    p('A human trophoblast gene and its mouse ortholog can each lie close to a marked endogenous retroviral fragment for different reasons. The fragments could contribute to regulation in each lineage. Alternatively, the two regions could share a permissive chromatin environment that marks many sequences, including repeats. Both processes can produce the same list of genes. They make different predictions about positions a few kilobases away.')
    p('Comparisons of rodent trophoblast stem cells implicated ERVs in species-specific placental enhancer activity [1]. Comparative work in primate and rodent placentae linked lineage-specific regulatory changes to particular ERV families [2]. In human trophoblast cells, Frost and colleagues reported that 12 genes had nearby active elements from selected families in both human and mouse, including ZFP42. Ten were expressed in both systems under their criteria [3]. This historical example motivates a population question. How many shared neighborhoods should we expect given the number and distribution of opportunities in each species?')
    p('The denominator matters twice. A gene surrounded by many annotated fragments has many chances to receive a positive call. A highly active domain can also carry broad histone peaks across multiple neighboring positions. A comparison that accounts for fragment abundance can still attribute a regional association to the sequence class that happened to be scored. Comparative analyses of regulatory elements likewise distinguish the ancestry of a sequence from activity at its syntenic position [4]. Functional evaluation in stem cells shows why a chromatin annotation alone cannot resolve gene regulation [5].')
    h('Two estimands, two units of observation')
    p('First, we estimated the excess number of ortholog pairs with a marked fragment in both species over a conditional expectation. We call this regional recurrence. Second, we estimated how much larger that excess was at ERVs than at nonrepeat positions near the same genes. This direct difference asks whether local position distinguishes the two signals. A separate alignment analysis examined the evidence for distinct insertion histories.')
    h('Analysis history')
    p('The published comparison and the broad screen had already been inspected during protocol development. Assay substitution, matched controls and tests of peak localization were developed subsequently. We froze the supplied definitions before retrieving the public inputs anew. The reanalysis, including the additional sensitivity models and simulations, is exploratory. Rerunning the computations supplies a reproducibility check. It adds no new biological samples.')
    page('Methods','Defining the opportunity to observe a mark')
    h('Reconstruction of the selected families')
    p('We filtered the supplied BioMart table to nonempty stable identifiers appearing once in each species before joining the two SeqMonk tables [3]. We measured the distance from the reported strand-specific gene boundary to the nearest selected interval. The threshold was strictly below 50,000 bp in each species. We checked the two bases on either side of the threshold, retained source multiplicities for reconstruction and excluded every multiply joined pair before inference. We compared the identifiers with Supplementary Table 3 of Frost et al. We did not reinterpret the authors’ normalized expression criterion from their raw columns.')
    h('Genome-wide opportunity frame')
    p('We used GENCODE v38 on hg38 and M25 on mm10 [10]. We restricted the analysis to autosomal protein-coding genes, removed identifier versions and represented the transcription start site (TSS) by the strand-aware outer gene boundary. We converted one-based closed annotations to zero-based half-open intervals. At an even-length interval we used the lower of its two central bases.')
    p('Candidates were UCSC RepeatMasker LTR fragments at least 100 bp long in ERV1, ERVK or ERVL. We excluded MaLR. We rejected midpoints within or exactly 2 kb of any annotated gene or transcript start, those equidistant from two coding starts and those assigned to a start shared by multiple coding genes. Each remaining midpoint was assigned to its nearest coding start. A gene pair entered the analysis if each gene had at least one such fragment strictly within the chosen radius. All coding starts competed for assignment, including those outside the ortholog set.')
    h('Chromatin endpoint')
    p('We used processed CUT&Tag calls from GSE200761 for human CT27 and mouse EGFP trophoblast stem cells [3]. We excluded differentiated cells. Each species contributed one peak set per mark. We scored a midpoint when it overlapped H3K27ac and H3K4me1 and lacked H3K4me3. Each gene contributed a single binary indicator regardless of how many fragments qualified. Absence of a called peak can reflect limited sensitivity.')
    p('For local activity we counted H3K27ac peak midpoints that passed the same chromatin and assignment rules and fell outside all RepeatMasker intervals. We used the supplied expression split above −1 on its original scale as an adjustment variable. Neither expression nor activity determined eligibility.')

    page('Methods','Estimating recurrence and local preference')
    h('Conditional reference distribution')
    p('For each species we grouped fragment counts as 1, 2–4 or at least 5, and recorded any local nonrepeat activity and the expression indicator. Crossing these categories defined strata. For a stratum of N pairs with H human positives and M mouse positives, the expected overlap is HM/N under conditional independence. We summed expectations and convolved the hypergeometric distributions, fixing both margins. The two-sided probability is twice the smaller inclusive tail, capped at one.')
    p('We estimated a common odds ratio by tilting each overlap probability by the odds ratio raised to its overlap count. We inverted equal-tail conditional tests for 95% limits. This model assumes exchangeability within strata and independence across them. We report the excess R as 1,000 times observed minus expected overlap divided by the number of eligible pairs. The primary radius was 50 kb. We retained the 25 and 100 kb comparisons regardless of their direction.')
    h('Matched positions and peak resolution')
    p('For each fragment we tested offsets of 2, 3, 4 and 5 kb in ascending order, starting to the right for even midpoints and left for odd ones. We took the first unused nonrepeat point assigned to the same gene under identical distance and promoter rules, without examining its activity. We rebuilt bins from matched counts and compared the two position types on identical gene pairs. The direct estimand D is R for ERVs minus R for controls. A second statistic uses the within-stratum covariance of ERV minus control indicators across species, multiplied by 1,000. It retains ties and can increase through recurrent control preference.')
    p('We checked sharing of entire H3K27ac and H3K4me1 intervals. For a stricter localized call, a marked position had to lie inside its acetylation peak and within 500 bp of a maximum-signal span no wider than 250 bp. SEACR field 6 can span tied maxima [6]. These scales define an exploratory localization test. Failing it does not establish inactivity.')
    h('Dependence and model checks')
    p('We linked overlapping windows transitively on either genome and resampled whole components. We refitted margins in 2,000 draws for the screen and 10,000 paired draws for specificity and localization. We also rotated mouse residuals in chromosomal order within strata, preserving pairing. Simulations tested uncertainty under independence, block dependence and shared activation. Further details and sensitivity definitions appear in the supplement.')
    page('Results','From the published panel to the broader screen')
    p('All 12 pairs agreed with the published supplementary table, including ZFP42. No joined row fell within two bases of the 50 kb boundary. The 15,341 source rows represented 15,313 distinct pairs. Removing all 53 rows from 25 multiply joined pairs left 15,288. Of these, 652 human and 351 mouse genes met the original distance rule. The 12 shared pairs fell below the simple expectation of 14.97 (odds ratio 0.79, 95% interval 0.40–1.41). This descriptive calculation ignores both local opportunities and shared intervals.')
    h('An opportunity denominator defined before scoring activity')
    p('Among 14,740 autosomal coding pairs, 5,062 lacked an eligible fragment on at least one side. The expanded screen therefore comprised 9,678 pairs. Changing the family definition, coordinate assignment and chromatin endpoint together changes the scientific question. The two screens cannot isolate the effect of any one of these changes.')
    start=Y+7;Y=start
    txt(L,Y+11,'A    Gene pairs',11,'Strong',teal)
    flow=[('Unambiguous joins',15288),('Coding in both',15277),('Autosomal',14740),('Bilateral opportunity',9678),('Near controls available',9176)]
    for i,(lab,num) in enumerate(flow):
        y=Y+24+24*i
        txt(L,y+10,lab,9.5)
        box(L+127,y,280,12,'#EDF2F3');box(L+127,y,280*num/15288,12,teal if i==3 else blue)
        txt(R,y+10,f'{num:,}',10,'Strong',ink,'right')
    Y+=163
    txt(L,Y,'B    Fragment midpoints',11,'Strong',teal)
    tab=[['Assigned within 100 kb','119,873','185,250'],['Within 50 kb','83,606','138,176'],['Within the primary gene pairs','62,700','83,266'],['Matched sites in the paired comparison','52,023','75,487']]
    Y+=10
    table(['Site filter','Human','Mouse'],tab,[260,100,100],9.5,20)
    save(pd.DataFrame(flow,columns=['stage','pairs']),'Figure1')
    fig(1,start)
    caption('Figure 1. Eligibility of genes and fragments. A, all bars use the unambiguous joins as the denominator. The final row is the paired subset. B, a gene can contribute several fragments. The first two rows cover all eligible autosomal coding genes. The last two use two-sided ortholog cohorts. Assignment precedes assessment of chromatin.')
    p('Restricting the expanded design to the original family list left just 64 pairs and two joint positives against 1.33 expected. The observed count reached its conditional upper boundary. This small subset provides little information about a common odds ratio.')
    page('Results','Regional recurrence across windows and assays')
    p('In the primary cohort, 664 human and 1,966 mouse genes were positive. The 254 joint positives exceeded the conditional expectation of 216.67 by 37.33 pairs, or 3.86 per 1,000 (component bootstrap interval 1.97–5.80). The conditional odds ratio was 1.62 (95% interval 1.29–2.02, two-sided model P = 0.0000262). The observed count was 1.17 times the expectation. Of 125 strata, 65 allowed overlap to vary. Total support ranged from 48 to 554.')
    models=js(A/'models.json')
    ext=read('extensions/regional.tsv').set_index('model')
    src=[('25 kb',models['window25']),('50 kb',models['main']),('100 kb',models['window100']),('Nonoverlap',models['nonoverlap']),('No expression',models['no_expression_conditioning']),('Without ZFP42',models['without_ZFP42']),('CUT&Tag, Ac',ext.loc['cuttag_ac'].to_dict()),('ChIP, Ac',ext.loc['chip_ac'].to_dict())]
    save(pd.DataFrame([dict(name=n,**r) for n,r in src]),'Figure2')
    Y+=8;start=Y
    for pos,s in [(L,'Analysis'),(L+95,'Pairs'),(L+150,'Joint / expected'),(L+263,'Conditional odds ratio'),(R-76,'95% limits')]:txt(pos,Y+9,s,9,'Strong',teal)
    Y+=20
    fx=lambda k:L+251+math.log(k/.85)/math.log(2.85/.85)*140
    ticks(fx,[1,1.5,2,2.5],Y,200,1)
    for i,(name,r) in enumerate(src):
        y=Y+i*25+12;col=teal if i==1 else (ochre if i>=6 else blue)
        txt(L,y+3,name,9.5,'Strong' if i==1 else 'Sans',col)
        txt(L+119,y+3,f"{r['N']:,}",9.5,'Sans',ink,'right')
        txt(L+222,y+3,f"{r['both']} / {r['expected']:.2f}",9.5,'Sans',ink,'right')
        interval(fx,r['lo95'],r['hi95'],y,col);dot(fx(r['OR']),y,3.8,col)
        txt(R-5,y+3,f"{r['lo95']:.2f}–{r['hi95']:.2f}",9.2,'Sans',ink,'right')
    Y+=226;fig(2,start)
    caption('Figure 2. Overlap and interval estimates. Points show the conditional estimate with 95% equal-tail limits on a logarithmic scale. The reference line marks an odds ratio of one. Ac denotes H3K27ac alone on the common callable frame. Nonoverlap uses disjoint neighborhoods in both genomes.')
    p('After thinning, 168 of 5,843 pairs were positive against 142.98 expected. The chromosomal rotation gave P = 0.0001. Leaving out each of the ten most frequent active repeat labels per species gave excesses of 3.66–4.01 per 1,000. No single chromosome reversed the sign. Merging fragments and changing the start definition gave similar estimates (Table S2).')
    p('On a common frame of 9,669 pairs, acetylation alone gave 347 joint positives for CUT&Tag and 487 for ChIP. Only 180 were shared. Both assays showed regional recurrence, even after thinning, but they frequently identified different genes. The human ChIP material also used CT27 [11]. These analyses probe assay sensitivity within the same comparison.')

    page('Results','Nearby controls share much of the signal')
    p('Matching retained 9,176 pairs. The ERV arm had 239 joint positives against 201.47 expected, and the control arm had 226 against 204.24. Their respective conditional odds ratios were 1.69 (1.34–2.14) and 1.42 (1.10–1.83). The direct difference was 1.72 per 1,000 (95% paired interval −0.11 to 3.56). Chromosome jackknife ranges also crossed zero in human (−0.54 to 3.97) and mouse (−0.46 to 3.89). These estimates leave room for a modest ERV advantage.')
    start=Y+7;Y=start
    txt(L,Y+10,'A    Positions sharing both peaks among jointly marked pairs',10.7,'Strong',teal)
    z=js('audit/specificity.json');q=z['peak_sharing']
    save(pd.DataFrame([dict(species=s,**q[s]) for s in 'hm']),'Figure3A')
    for j,s in enumerate('hm'):
        y=Y+23+21*j
        txt(L,y+9,['Human','Mouse'][j],9.5)
        a,b=q[s]['same_peak_in_each_mark'],q[s]['jointly_marked']
        box(L+65,y,245,10,'#F1CBB4');box(L+65,y,245*a/b,10,teal)
        txt(R,y+9,f'{a:,} / {b:,}    ({a/b:.1%})',9.7,'Strong',ink,'right')
    Y+=84
    txt(L,Y,'B    Excess joint positives per 1,000 gene pairs',10.7,'Strong',teal)
    sp=read('audit/specificity.tsv')
    z0=sp[sp.adjustment.eq('original')].iloc[:3]
    rows=list(zip(['ERV','Nonrepeat','Difference'],z0.estimate,z0.lower,z0.upper))
    rows.append(('Localized difference',*q['localized']['estimates']['direct'].values()))
    save(pd.DataFrame(rows,columns=['arm','estimate','low','high']),'Figure3B')
    Y+=10
    x=lambda k:L+134+(k+1)*29
    ticks(x,[-1,0,1,2,3,4,5,6],Y,103,0)
    for i,(name,est,lo,hi) in enumerate(rows):
        y=Y+13+i*25;col=blue if i<2 else ochre
        txt(L,y+3,name,9.4,'Strong' if i>=2 else 'Sans',col)
        interval(x,lo,hi,y,col);dot(x(est),y,3.8,col)
        txt(R,y+3,f'{est:.2f}  ({lo:.2f}, {hi:.2f})'.replace('-','−'),9.2,'Sans',ink,'right')
    Y+=140
    txt(L,Y,'C    Influence of individual gene pairs on the broad difference',10.7,'Strong',teal)
    a=read('checks/paired_influence.tsv')
    vals,edges=np.histogram(a.leave_one_out,bins=np.linspace(1.59,1.84,51))
    save(pd.DataFrame(dict(left=edges[:-1],right=edges[1:],n=vals)),'Figure3C')
    x=lambda t:L+12+(t-1.59)/.25*(D-25)
    for k,j in zip(edges,vals):
        hh=np.log10(j+1)*12
        box(x(k),Y+58-hh,8,hh,blue)
    line(x(1.59),Y+58,x(1.84),Y+58,grey)
    line(x(rows[2][1]),Y+6,x(rows[2][1]),Y+58,ochre,1)
    for n in [1.60,1.65,1.70,1.75,1.80]:txt(x(n),Y+71,f'{n:.2f}',8.5,'Sans',grey,'center')
    Y+=82;fig(3,start)
    caption('Figure 3. Spatial resolution and the matched contrast. A, denominators are jointly marked sites among 52,023 human and 75,487 mouse matches. B, estimates and 95% percentiles from 10,000 paired component draws across 9,176 gene pairs. C, each deletion refits margins. Histogram height is log10(count + 1), with the full estimate in orange. Deletion estimates range from 1.60 to 1.82 per 1,000.')
    p('Median H3K27ac widths were 6.41 kb in human and 6.36 kb in mouse. Only 20 gene pairs distinguished the two site types in both species. Eight favored ERVs twice and six favored controls twice. The centered preference product was 0.94 per 1,000 (−0.07 to 1.81). Localization retained 21 joint ERV positives and 11 joint control positives. Its smaller difference remained imprecise.')
    page('Results','Sensitivity to the background model')
    p('Both arms were sensitive to adjustment for local activity. Removing that covariate raised the excess from 4.09 to 9.67 per 1,000 for ERVs and from 2.37 to 8.71 for controls. The difference fell by 0.76 (paired interval −1.98 to 0.41). Conditioning on opportunity alone reduced it by 1.00 (−2.35 to 0.30). Local nonrepeat activity can absorb part of the comparator signal, whereas coarser bins leave more heterogeneity. These changes do not identify which adjustment is least biased.')
    h('Table 1. Direct differences per 1,000 gene pairs')
    rows=[['Original adjustment','9,176','4.09','2.37','1.72','−0.11 to 3.56'],['Omit local activity','9,176','9.67','8.71','0.96','−1.28 to 3.15'],['Opportunity alone','9,176','12.45','11.72','0.72','−1.65 to 3.02']]
    sen=read('matched/contrasts.tsv')
    for lab,i in [('Masked near sites',0),('Flanking activity',3),('Near, common subset',4),('Far, common subset',5),('Other transposons',7)]:
        r=sen.iloc[i]
        rows.append([lab,f'{r.pairs:,}',f'{r.erv:.2f}',f'{r.comparison:.2f}',f'{r.direct:.2f}',f'{r.lo:.2f} to {r.hi:.2f}'.replace('-','−')])
    table(['Model or comparator','Pairs','ERV','Control','Difference','95% interval'],rows,[146,54,49,60,67,103],9.4,21)
    caption('Each row compares positions within a common cohort. The first three rows share 10,000 draws. Additional controls use 2,000 component draws. Intervals describe the difference. The last row uses length-matched LINE, SINE or DNA transposon fragments. Subsets differ in their eligible genes and sites.')
    p('After masking, GC content remained higher at ERVs than at near controls, with standardized differences of 0.47 in human and 0.25 in mouse. Mouse mappability also differed (−0.13). Models fitted on separate genomic components gave a residual difference of 0.87 per 1,000. Replacing local activity with activity in flanking 50–100 kb intervals gave 0.97. Neither adjustment establishes complete control of detection bias.')
    p('Matching positions 10–25 kb away while preserving distance to the TSS retained only 3,119 pairs. On this same subset, the near contrast was 0.14 and the farther contrast 2.16 per 1,000. Both intervals crossed zero. The geometry favors positions on opposite sides of a start. The difference against other transposons was negative and likewise uncertain.')

    page('Results','Alignment evidence and the limits of attribution')
    p('The first comparison asked whether both genes had an ERV with aligned flanks and a short intervening gap in a sister genome. We queried human intervals against rhesus macaque and mouse intervals against rat. Among 158 eligible pairs, seven human and twelve mouse genes had a marked candidate. None was positive in both species, against 0.46 expected. The conditional odds ratio was at zero with an upper 95% limit of 14.56. Power at twofold odds was only 1.15%.')
    start=Y+7;Y=start
    txt(L,Y+10,'A    Gene pairs passing the sister-genome screen',10.7,'Strong',teal)
    Y+=20
    counts=[('Any eligible fragment','9,678'),('Classified in both','7,019'),('Short gap in both','158')]
    for j,(lab,n) in enumerate(counts):
        u=L+j*166
        box(u,Y,151,51,pale if j<2 else '#FAEDE4')
        txt(u+9,Y+21,n,15,'Strong',teal if j<2 else ochre)
        txt(u+9,Y+40,lab,9,'Sans',ink)
        if j<2:line(u+151,Y+25,u+166,Y+25,grey,1)
    Y+=77
    txt(L,Y,'B    Reciprocal flank coverage in each comparison genome',10.7,'Strong',teal)
    Y+=11
    if Path('history/comparisons.tsv').exists():
        info=read('history/comparisons.tsv')
        save(info,'Figure4')
        for j,r in info.iterrows():
            y=Y+j*19
            txt(L,y+10,r.source+'  /  '+r.target,9.3)
            box(L+120,y,225,10,'#E6ECEE')
            box(L+120,y,225*r.reciprocal/r.loci,10,teal if j<4 else blue)
            txt(R,y+10,f'{r.reciprocal:,} / {r.loci:,}   ({r.reciprocal/r.loci:.1%})',9.4,'Sans',ink,'right')
    Y+=161;fig(4,start)
    caption('Figure 4. Evolutionary evidence. A, a classified gene has at least one aligned midpoint or short-gap call. B, bars give the fraction of all primary fragments whose flanks met reciprocal alignment criteria. The gray remainder failed those criteria. Coverage measures mapping feasibility. Neither successful mapping nor a gap alone identifies insertion polarity.')
    p('The broader comparison included marmoset, guinea pig, dog and reciprocal human–mouse mappings. Requiring both flanks to return near their source coordinates sharply reduced coverage across distant species. Missing projections remained unknown. Only 18 gene pairs retained provisional states for both a sister and a deeper relative on each side. No pair retained all four comparison states on both sides. The alignment exercise cannot date the onset of chromatin activity.')
    h('Promoter contacts')
    p('We checked human stem-cell loops [9] at 5 and 10 kb. No near-control comparison could place both sites in distinct bins at equal bin distance from the promoter. Farther controls yielded no supporting loops on either side under that rule. The shortest reported loop spanned 35 kb between bin starts, limiting overlap with these short-range tests. Contact evidence therefore could not validate the proposed targets.')
    page('Discussion','Regional activity can explain recurrent labels')
    p('The selected-family list and the broad screen answer different questions. Twelve shared genes were compatible with the marginal frequencies in the original comparison. Across a much broader set of fragments, the same genes received positive calls in both species more often than predicted by fragment supply, local activity and the expression split. The effect persisted across start definitions, repeat merging, window thinning and acetylation assays. On the absolute scale it amounted to approximately four additional jointly positive neighborhoods per thousand.')
    p('The direct comparison qualifies that result. Nearby nonrepeat points also showed excess overlap. The median acetylation peak exceeded even the largest near-control offset, and most jointly marked positions shared the same two activating intervals. Such controls are informative about local discrimination, but they can share the biological signal an ERV helps produce. Conversely, farther controls change the spatial context and greatly reduce the number of comparable genes. Neither result establishes equivalence.')
    h('Why a nonzero difference can arise without specificity')
    p('In simulations, correlated regional activation alone produced an odds ratio of 1.5 by design. With unequal observed arm prevalences, an equal response to shared background generated a population difference of 0.58 per 1,000. Paired intervals excluded that true value in 4.4% of simulations but excluded zero in 9.8%. Even an apparently precise positive contrast could therefore be misleading as a test of mechanism. The estimated shift needed for 80% power in that scenario was about 2.48 per 1,000, larger than the observed contrast.')
    h('Limits and implications')
    p('Cultured trophoblast stem cells represent two systems and a single species contrast. Genes and chromosomal segments do not replicate that contrast. Common ancestry of annotated sequence, correlated expression, unmeasured domain organization and species differences in peak detection remain plausible contributors. In particular, short-read observability is difficult to harmonize for young repeats. A nearest coding start can miss a distal target or assign the wrong promoter.')
    p('A second caveat is statistical power. The narrow gap criterion selected unusually sparse events, so the absence of a joint positive is compatible with a wide range of effects. Even a reliable date for insertion would leave the acquisition of regulatory function undated.')
    p('The strongest evidence concerns the regions in which chromatin marks recur. The data do not establish preferential ERV recruitment, adaptive convergence or functional enhancer acquisition. Resolving those possibilities will require independently sampled cell systems, site-level evidence of insertion history and direct evidence linking a marked interval to regulation of a particular gene.')
    page('References','References and declarations')
    refs=read('refs/references.tsv')
    refs.loc[refs.number==7,['volume','pages']]=['46','e120']
    refs.loc[refs.number==10,'year']=2021
    refs.journal=refs.journal.map(html.unescape)
    refs.to_csv(P/'bibliography.tsv',sep='\t',index=False)
    for r in refs.itertuples():
        s=f'{r.authors.rstrip(".")}. {r.title.rstrip(".")}. {r.journal} {r.volume}, {r.pages} ({r.year}). doi.org/{r.doi}'
        md.append(f'{r.number}. '+s)
        txt(L,Y+10,r.number,9.5,'Strong',teal)
        start=Y;Y=block(s,L+23,Y,D-23,9.9,13.2,'Sans')+6
        C.linkURL('https://doi.org/'+r.doi,(L+23,H-Y+4,R,H-start),relative=0,thickness=0)
    h('Data and code availability')
    p('This analysis uses public processed records. Source identifiers, URLs, checksums, analysis scripts, figure data and a technical supplement accompany the manuscript. The core inputs include GSE200761, GSE208361, GSE42207, the Frost source repository, GENCODE and UCSC tracks. Source terms apply. No public deposit of this package is claimed.',9.8,13.4)
    h('Research transparency')
    p('This exploratory computational reanalysis used no new specimen collection or participant linkage. AI assistance (OpenAI Codex) was used for code, statistical checks, literature screening, figures and drafting. Authorship, affiliations, responsibility for the work, funding, competing interests and any required institutional determinations remain unverified. No ethics approval is implied.',9.8,13.4)
    finish()

def supplement():
    global Y
    begin('Supplement')
    page('Source reconstruction','Table S1. Reproduction of the published panel')
    p('We compared Supplementary Table 3 from Frost et al. [3] with the original selected-family intervals and strand-aware SeqMonk coordinates. The element labels and distances below are source-panel measurements. They differ in definition from the midpoint calls in the expanded analysis. Both species’ stable IDs are supplied in the source tables.')
    tab=read('new_review/benchmark_ids.tsv')
    table(['Human','Element','bp','Mouse','Element','bp'],[[r.human_symbol,r.human_element,f'{r.human_distance:,}',r.mouse_symbol,r.mouse_element,f'{r.mouse_distance:,}'] for r in tab.itertuples()],[85,78,56,103,87,56],9.5,21,(0,1,3,4))
    caption('All 24 distances matched the published worksheet. THRSP and KCTD14 share an element in each genome. Thus the 12 genes need not represent 12 distinct regulatory events. ZFP42 is a historical example and receives no special weight in the screen.')
    h('Distance thresholds and source multiplicity')
    au=js(A/'audit.json')
    rows=[]
    for name,r in [('Raw, 50 kb',au['raw_50kb'])]+[(str(int(k)//1000)+' kb',r) for k,r in au['sensitivity'].items()]:
        rows.append([name,f"{r['N']:,}",r['H'],r['M'],r['both'],f"{r['expected']:.3f}",f"{r['OR']:.3f}",f"{r['p_two']:.3f}"])
    table(['Source','N','H','M','Joint','Expected','OR','P'],rows,[100,62,46,46,50,73,55,50],9.3,20)
    caption('Only the first row retains multiple joins. H and M count positive genes on each side. The one-stratum hypergeometric calculations are descriptive. No threshold was selected on the basis of its probability.')
    page('Regional models','Table S2. Regional sensitivity estimates')
    ext=read('extensions/regional.tsv').set_index('model')
    models=js(A/'models.json')
    lab=['Primary, 50 kb','25 kb','100 kb','Remove expression','Ac without H3K4me1','Original families','Thin windows','Remove ZFP42']
    rows=[]
    def f(num):return '∞' if num is None else f'{num:.2f}'
    for name,r in list(zip(lab,models.values()))+[(n,ext.loc[k]) for k,n in [('half','Half coverage'),('longest','Longest transcript'),('merge','Merged fragments'),('shared','Shared starts'),('cuttag_ac','CUT&Tag Ac only'),('chip_ac','ChIP Ac only'),('cuttag_ac_thin','CUT&Tag Ac, thin'),('chip_ac_thin','ChIP Ac, thin')]]:
        rows.append([name,f"{r['N']:,}",r['both'],f"{r['expected']:.2f}",f(r['OR']),f(r['lo95'])+'–'+f(r['hi95']),f"{r['p_two']:.3g}"])
    table(['Comparison','Pairs','Joint','Expected','OR','95% limits','Model P'],rows,[132,55,50,62,40,78,60],9.25,19)
    caption('Ac without H3K4me1 retains the H3K4me3 veto. The last four rows require only acetylation. For the original families the estimate is unbounded at the upper support limit. Probabilities are two-sided and unadjusted. No locus or pathway discovery tests were performed.')
    h('Annotation and assay checks')
    p('We used the longest protein-coding transcript by summed exon length with stable ID tie breaking. We also assigned coincident starts jointly, or merged overlapping and nearby same-label, same-strand fragments separated by at most 100 bp before filtering on length. Half coverage required at least 50% coverage for each activating mark and less than 50% for H3K4me3. One mouse fragment gained a positive call, with no gene-level change.',10.4,14.7)
    p('We tested all 83,606 human points in hg38. Mapping 138,176 mouse midpoints from mm10 to mm9 excluded 132 unaligned points and 251 on unsupported chromosomes. We read the original mouse broad peaks in mm9 (GSM1035380) and used GSE208361 human H3K27ac calls. Common-frame results compare both assays on identical opportunities.',10.4,14.7)

    page('Specificity','Local controls and spatial dependence')
    h('Table S3. Paired gene states')
    q=read('audit/paired_states.tsv')
    names=['Neither','Control only','ERV only','Both']
    a=q.iloc[:,1:].to_numpy(dtype=int)
    assert a.sum()==9176 and a[1:3,1:3].sum()==20
    rows=[[n,*r,r.sum()] for n,r in zip(names,a)]+[['Total',*a.sum(axis=0),a.sum()]]
    table(['Human / mouse',*names,'Total'],rows,[110,72,86,67,62,64],10,23)
    caption('Each cell counts ortholog pairs. A gene is positive if any position in the corresponding set is positive. Both means at least one of each, which need not involve the same fragment–control pair. The central four cells carry directional information in both species.')
    p('Within the 20 double-discordant pairs, eight favored ERVs twice against 7.17 expected. Conditional support was 6–8, with a boundary estimate and two-sided P = 0.67. Different genes contribute ties by absence or ties by joint activity. Discarding both kinds of ties changes the target population.')
    h('Peak identity and localization')
    p('Among 779 jointly marked human position pairs, 770 shared one H3K27ac peak and 778 shared one H3K4me1 peak. The intersection was 769. Among 3,346 mouse pairs the corresponding counts were 3,309, 3,343 and 3,309. Of 7,764 human and 15,310 mouse autosomal acetylation peaks, 807 and 696 had maximum spans longer than 250 bp. Localized calls retained 194 human and 523 mouse positive genes for ERVs and 115 and 445 for nonrepeat positions.',10.7,15.2)
    h('Linked-component and rotation diagnostics')
    p('We joined starts less than 100 kb apart on either assembly and took transitive closure. The regional screen had 4,911 components with at most 21 pairs. Matching gave 4,941 components with at most 15 pairs. The historical 2,000-draw paired interval was −0.06 to 3.64 per 1,000. The 10,000-draw interval used the same resampled components across adjustments and localization.',10.7,15.2)
    p('For 9,999 rotations within mouse chromosome and stratum, 9,287 screen pairs and 8,785 matched pairs could move. Centered two-sided plus-one probabilities were 0.0001 and 0.0206. Dropping immobile records and refitting gave 0.0001 and 0.0178. Rotation breaks shared regional activation in both arms. It cannot determine whether their paired difference excludes zero under a shared background.',10.7,15.2)
    page('Model diagnostics','Calibration under regional activation')
    p('Each scenario used 1,000 datasets, retaining empirical strata and genomic components. For the regional test we sampled fixed-margin overlaps or generated binary pairs with the specified odds ratio and empirical marginal probabilities. Blocked draws used a common uniform variable within a component with probability 0.5 per record and species. The shared-state scenario used correlated component signs instead. These are stress tests, not fitted spatial parameters.',10.7,15.3)
    h('Table S4. Regional and paired calibration')
    rows=[]
    for file,names in [('regional',['Fixed null','Fixed OR 2','Independent','Blocked null','Equal rates, blocked','Shared regional state','Blocked OR 2']),('specificity',['Independent','Blocked','Shared, equal rates','Shared, unequal rates','ERV OR 2','ERV OR 2, blocked'])]:
        t=read('calibration/'+file+'_summary.tsv')
        assert len(t)==len(names)
        for name,r in zip(names,t.itertuples()):
            rows.append(['OR' if file=='regional' else 'D',name,f'{r.target:.3f}',f'{r.mean_estimate:.3f}',f'{r.coverage_95:.1%}',f'{r.reject_reference:.1%}'])
    table(['Test','Scenario','Target','Mean','Coverage','Reject ref.'],rows,[44,162,63,59,76,71],9.2,18,(0,1))
    caption('Targets are conditional odds ratios or differences D per 1,000. Coverage refers to the generating target. Reference rejection uses OR = 1 or D = 0. The independent null and shared background with equal arm rates have true D = 0. The shared unequal case has a nonzero target despite identical activation weights.')
    p('For each species and stratum, we multiplied the four state probabilities by 1 + z tanh(α + 0.9k), where k counts positive arms and z is a component sign. We chose α for normalization. Signs had correlation 0 or 0.8 between species. Averaging over signs preserves local concordance. We derived population targets by summing joint state probabilities and used 2,000 paired resamples per dataset. Checks with 10,000 resamples changed one coverage classification among 600.',10.3,14.4)
    p('Model reliability required target rejection at most 7.5% and coverage at least 90%. Fixed-margin power at OR 2 exceeded 99.9%. Inverting the rejection region gave 80% power at OR 1.39. The paired detectable shift assumes the interval distribution translates without changing shape. These checks do not calibrate a causal interpretation.',10.3,14.4)

    page('Additional controls','Masking, matching and held-out predictions')
    p('We screened 201 bp windows centered on ERVs and controls. Each had to lie inside the assembly with no ambiguous bases or ENCODE blacklist v2 overlap [8]. We required the central base to lie in the Umap 100-mer single-read track [7] and computed GC fraction and the proportion of covered bases across the window. This proxy measures whether some unique read can cover a base. It cannot reproduce the actual paired 150 bp discovery reads or differences in trimming, mismatches and alignment filters.')
    p('At each eligible fragment we considered 10–25 kb offsets in 500 bp steps or midpoints of LINE, SINE and DNA transposon annotations at least 100 bp long. We retained the gene, excluded promoter-proximal points and disallowed reuse. For farther nonrepeat controls we excluded all repeats. Calipers were 5 kb for absolute TSS distance and 0.05 each for GC and mappability. Other transposons additionally required length within 20%. We minimized summed differences divided by their calipers and broke ties by genomic position. Matching preceded outcome evaluation.')
    h('Table S5. Marginal standardized differences')
    rows=[]
    for arm,tag,name in [('c','masked','Near'),('far','far','Farther'),('te','te','Other TE')]:
        z=read('matched/balance.tsv')
        for s in 'hm':
            t=z[(z.arm==arm)&(z.subset==tag)&(z.species==s)].set_index('covariate')
            rows.append([name,'Human' if s=='h' else 'Mouse',f'{t.n.iloc[0]:,}',*[f'{t.smd[k]:.3f}' if k in t.index else '—' for k in ['d','gc','map','length']]])
    table(['Comparator','Species','Sites','TSS','GC','Umap','Length'],rows,[100,75,65,58,56,60,61],9.4,19,(0,1))
    caption('Difference of site means (ERV minus comparator) divided by the root mean of the two variances. Absolute differences above 0.10 triggered a confounding warning. Site counts refer to the retained bilateral subsets. Length is defined only for the repeat comparator.')
    p('For 9,069 callable pairs, we used separate ridge logistic regressions by species and arm. Five outer folds kept linked 100 kb-radius neighborhoods together. Three inner folds selected inverse penalties from 0.01, 0.1, 1 and 10 using log loss. Predictors included count, divergence, length, coding-start density, local ERV bases, flanking activity, distance, GC, Umap, expression and local nonrepeat activity. We standardized in training folds. Mean products of held-out residuals multiplied by 1,000 were 3.50 for ERVs and 2.63 for controls. Predictions are sensitivity estimates.',10.4,14.7)
    page('Evolutionary analysis','Alignment criteria and partial histories')
    p('The short-gap screen tested four flanking bases 50 and 150 bp outside each boundary plus the midpoint. Flanks had to map uniquely and collinearly on one chain with 85–115 bp between each outer and inner probe. A missing midpoint with 60–140 intervening bases qualified. A midpoint on the same chain qualified as aligned. Other cases remained unresolved. These probes select a narrow subset that can miss insertions preceding the split from the sister species.',10.6,15)
    p('We separately projected both 150 bp flanks, requiring at least 120 aligned bases per flank, unique chain support, aligned inner endpoints, preserved order and orientation, and reciprocal return within 20 bp. Gap overlaps were excluded. We required exactly one overlapping annotation with the same repeat label, orientation and boundaries within 20 bp for provisional presence. We treated an interval of at most 20 bp without an overlapping repeat or assembly gap as provisionally empty. Conflicting and nested calls remained unknown.',10.6,15)
    h('Table S6. Provisional states after reciprocal mapping')
    info=read('history/comparisons.tsv')
    table(['Focal','Target','Returned','Compatible','Empty','Unknown'],[[r.source,r.target,*[f'{k:,}' for k in (r.reciprocal,r.compatible,r.empty,r.unknown)]] for r in info.itertuples()],[65,87,82,92,65,85],9.5,20,(0,1))
    caption('Counts refer to 62,700 hg38 and 83,266 mm10 primary fragments. Unknown includes failed projections. Returned counts precede assembly-gap and annotation checks. Compatible annotations are possible homologs, subject to family naming and incomplete assemblies.')
    ti=read('history/tiers.tsv').set_index('tier')
    p(f'We grouped human with rhesus and then marmoset, and mouse with rat and then guinea pig, with dog outside both. We enumerated internal states for each observed pattern with free root state and unknown terminals unconstrained. Loss cost was one and gain costs were 1, 2 and 5. We retained all minimum-cost origins. Across both sides, {ti.loc["deep","both"]:,} pairs had classifiable sister and deeper-relative evidence on a fragment per side. Only {ti.loc["complete","both"]:,} pairs had all four comparison states assigned on both sides. No independent taxonomic verification of family age or complete nested-insertion resolution was available. No locus was promoted to a supported separate gain.',10.6,15)
    p('Rebuilding opportunity bins using provisional sister states retained 3,767 pairs with 41 joint positives versus 32.45 expected (odds ratio 1.616, 95% limits 0.997–2.578, power 79.3% at twofold odds). The deeper tier had no variable overlap and the complete tier had no denominator. These are mapping sensitivities. They cannot distinguish gains from losses.',10.1,14.1)

    page('Provenance and scope','Reproducibility and evidence boundaries')
    h('Source and sample audit')
    p('GSE200761 is a subseries of GSE200763. We used the human GSM6043313–18 and mouse GSM6043321–26 panels. Some mouse sample descriptions repeat human processing text. We relied on the species-specific builds in the primary methods [3] and verified chromosome bounds in the BED and gene tables. Each mark has two sample records but a single processed call set per species. We could not estimate between-replicate variability from these files.',10.6,15)
    p('For ChIP we used human CT27 H3K27ac GSM7036266–67 (series peak file, hg38, MACS3) [11] and the mouse 129/Sv broad MACS calls (mm9, GSE42207) [1]. Additional sources included GSE212265, which reuses CT27, and mouse GSE316712. No verified untouched pair or comparable matched nonplacental panel entered the analysis. Human GSE237677 loops came from the merged stem-cell call set in Supplementary Data 7a [9]. Its 5 and 10 kb subsets contain 4,091 and 4,503 loops. They are resolution subsets of one call set.',10.6,15)
    h('Additional adjustment and contact support')
    p('For the annular covariate we divided counts of eligible nonrepeat peak midpoints by callable nonrepeat length. Peaks had to lie entirely in one 50–100 kb flank and avoid all original matched positions. We crossed presence of nonzero density with opportunity and expression bins. We kept linked 100 kb-radius neighborhoods together in the masked comparison and excluded missing denominators. This measure still uses the discovery assay.',10.6,15)
    p('At equal promoter-bin distance, 3,812 human farther-control comparisons at 5 kb and 4,651 at 10 kb separated all three bins. Neither arm had a called loop. With a 5 kb tolerance on physical distance, near controls gave four ERV links versus one control link at 5 kb, and five versus one at 10 kb. Multiple fragments reused links. We provide counts only. There was no replicated analysis of gene expression or promoter targeting.',10.6,15)
    h('Computation and search history')
    p('Python 3.13.18, NumPy 2.3.5, pandas 2.2.3 and SciPy 1.17.0 were used. Seeds were 260616 for thinning and the initial audit, 20261216 for the paired audit and 2026121701 for simulation. After a certificate-chain error, we verified fresh input hashes with a public CA bundle. An offline rerun matched 26 deterministic outputs. PubMed, Crossref and Europe PMC searches were attempted on 17 December 2026. Europe PMC keyword retrieval failed. The evidence ledger records search limits. Priority remains unresolved.',10.6,15)
    finish()

article()
supplement()
