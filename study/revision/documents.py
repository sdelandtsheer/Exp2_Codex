"""Generate article, supplements, internal review and cover from shared text and result files."""
from pathlib import Path
import math,csv,io,json,re,html
import pymupdf as fitz
from reportlab.platypus import SimpleDocTemplate, Paragraph, Table,TableStyle,KeepTogether
from reportlab.lib import colors
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
import docx
from docx.shared import Pt, Mm, RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.enum.text import WD_ALIGN_PARAGRAPH as ALIGN
from docx.enum.table import WD_TABLE_ALIGNMENT
from figures import rows,navy,muted,teal,line,num,out
def get(path):return Path(path).read_text(encoding='utf-8-sig').strip()
def source(k):return get(k+'.txt')
def refs():
    base=rows('../final/bibliography.tsv')
    def paper(i):
        if type(i)==int:
            d=base[i-1]
            auth=d['authors'];journal=d['journal']; title=d['title'];year=d['year'];vol=d['volume'];page=d['pages'];doi=d['doi']
        else:
            d=json.loads(get('citations/'+i+'.json'))['message']
            auth=', '.join(a['family']+' '+''.join(s[0] for s in re.findall(r'[^\W\d_]+',a['given'])) for a in d['author'][:3]) + (' et al.' if len(d['author'])>3 else '')
            title=html.unescape(re.sub('<.*?>','',d['title'][0]));journal=d['container-title'][0];year=d['published']['date-parts'][0][0];vol=d['volume'];page=d.get('page',d.get('article-number'));doi=d['DOI']
        return f"{auth.rstrip('.')}. {title.rstrip('.')}. {journal}. {year};{vol}:{page}. https://doi.org/{doi}"
    def web(title,url):return title+'. '+url+'. Accessed 17 Dec 2026.'
    def geo(n):return web(f'NCBI Gene Expression Omnibus. Series GSE{n}',f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE{n}')
    def rmsk(b):return web(f'UCSC Genome Browser. RepeatMasker annotations for {b}',f'https://hgdownload.soe.ucsc.edu/goldenPath/{b}/database/rmsk.txt.gz')
    return [paper(k) for k in [1,2,3,4,5,'MLT','PSG']]+[
      web('Branco Laboratory. Comparative analysis of human trophoblast ERVs','https://github.com/MBrancoLab/Frost_2022_hTroph/tree/11ce0d60767bc31f8ecf5ed7e5373c0f1cfcf983'),
      paper(10),web('GENCODE. Human release 38','https://www.gencodegenes.org/human/release_38.html'),
      web('GENCODE. Mouse release M25','https://www.gencodegenes.org/mouse/release_M25.html'),rmsk('hg38'),rmsk('mm10'),geo(200761),paper(6),paper(7),paper(8),
      paper('B6'),geo(316712),paper('TSC'),geo(212265),paper(11),geo(208361),geo(42207),
      web('UCSC Genome Browser. Genome assemblies, chains and comparative mapping resources','https://hgdownload.soe.ucsc.edu/downloads.html'),paper(9),geo(237677)]
panels=['Discovery','B6 mouse','CT27 ChIP','Both']
def ci(r,l='lower',u='upper'):
    return num(r[l])+' to '+num(r[u])
def dynamic(k):
    if k=='controls':
        t=[['Control comparison','Pairs','R, ERV','R, control','D','95% interval'],['Original near','9176','4.09','2.37','1.72','−0.11 to 3.56']]
        for name,c,a in [('Rematched near','wide','near'),('Same side only','same_side','near'),('Original passing calipers','old_caliper','original'),('Common, near','common','near'),('Common, far','common','far')]:
            d={r['metric']:r for r in rows('match/estimates.tsv') if r['adjustment']=='full' and r['cohort']==c and r['endpoint']=='broad'}
            v=d['D_'+a]
            t.append([name,v['N'],num(d['R_ERV']['estimate']),num(d['R_'+a]['estimate']),num(v['estimate']),ci(v)])
    if k=='panels':
        t=[['Panel','H','M','Joint','Expected','R','OR (95% limits)']]
        for panel,d in zip(panels,rows('cross/regional_OR.csv')):
            t.append([panel,d['H'],d['M'],d['both'],num(d['expected']),num(d['R']),num(d['OR'])+' ('+ci(d,'lo95','hi95')+')'])
    if k=='partition':
        t=[['Scoring','Both distinguish','Human only','Mouse only','D','95% interval']]
        for s,n in [('broad','Broad'),('localized','Localized'),('unshared','Shared set aside')]:
            d={v['term']:v for v in rows('partition/estimates.csv') if v['readout']==s}
            t.append([n]+[num(d[x]['per1000']) for x in ['both_informative','human_only','mouse_only','D']]+[ci(d['D'],'low','high')])
    if k=='changes':
        t=[['Panel','R','Change in R','D','Change in D']]
        for n,s in zip(panels,['discovery','mouse_B6','human_CT27_ChIP','both']):
            d={v['metric']:v for v in rows('assay/estimates.tsv') if v['scenario']==s}
            r=[n]
            for a in ['regional','direct']:
                v=d[a]
                r+=[num(v['estimate']),('—' if s=='discovery' else num(v['change'])+' ('+ci(v,'change_low','change_high')+')')]
            t.append(r)
    if k=='calibration':
        t=[['Endpoint','Scenario','Target ratio','Mean L','Coverage','Reject zero']]
        for r in rows('estimand/calibration.tsv'):
            act={'independent_blocks':'Independent','shared_equal':'Shared, equal','shared_unequal':'Shared, unequal','OR2_blocks':'ERV odds ratio 2'}
            t.append([r['endpoint'].capitalize(),act[r['scenario']],f"{float(r['target_ratio']):.3f}",f"{float(r['mean_L']):.3f}".replace('-','−')]+[f"{100*float(r[l]):.1f}%" for l in ['coverage_L','reject_zero']])
    return t
def supplement():
    s=get('../final/supplement.md')
    s=re.sub(r'(?<=\d),(?=\d\d\d\b)','',s)
    s=re.sub(r'\[(7|8|9|11)\]',lambda m:'['+{'7':'16','8':'17','9':'26','11':'22'}[m[1]]+']',s)
    s=s.replace('Only 0 pairs','No pairs').replace('Only the first row retains','Only the first row retains').replace('The historical 2000-draw','The initial 2000-draw')
    s=s.replace('The evidence ledger records search limits. Priority remains unresolved.','The search was targeted and cannot establish priority.')
    s=s.replace('These are stress tests, not fitted spatial parameters.','These scenarios illustrate sensitivity to spatial dependence. We did not fit the spatial parameters.')
    s=s.replace('Additional sources included GSE212265, which reuses CT27, and mouse GSE316712.', 'The three-mark substitutions below use GSE212265 and GSE316712.')
    return '# Technical supplement\n@ Additional file 1   /   Mobile DNA\n'+source('paper1').splitlines()[0][2:]+'\n'+s+'\n'+source('supp')
def parse(txt):
    seq=[]
    for s in txt.splitlines():
        s=s.strip()
        if not s:continue
        if s.startswith('|'):
            if s.startswith('|---'):continue
            if not seq or seq[-1][0]!='table':seq.append(('table',[]))
            seq[-1][1].append([x.strip() for x in s.strip('|').split('|')]);continue
        if s=='%references':
            for n,r in enumerate(refs(),1):seq.append(('ref',str(n)+'. '+r))
            continue
        if s.startswith('%'):seq.append(('table',dynamic(s[1:])));continue
        kind='p'
        for start,name in [('# ','title'),('## ','h'),('### ','h2'),('@ ','tag'),('! ','cap'),('~ ','note')]:
            if s.startswith(start):kind=name;s=s[len(start):];break
        if kind=='cap' and ' = ' in s:kind='eq'
        seq.append((kind,s))
    return seq
def dimensions(t,w):
    assert all(len(x)==len(t[0]) for x in t)
    widths=[max([pdfmetrics.stringWidth(str(k),('B' if j==0 else 'A'),8.55)+13 for j,k in enumerate(col)]) for col in zip(*t)]
    return [w*v/sum(widths) for v in widths]
def runs(s):
    return [(v,True if i%2 else False) for i,v in enumerate(s.split('*')) if v]
def rich(s):
    text=''.join(('<i>'+html.escape(v)+'</i>') if it else html.escape(v) for v,it in runs(s))
    text=re.sub(r'([NHMO])_s\b',r'\1<sub>s</sub>',text)
    text=re.sub(r'\br([ECB]{2})\b',r'r<sub>\1</sub>',text)
    return text
for nm,typ in [('S','georgia'),('SI','georgiai'),('SB','georgiab'),('SBI','georgiaz'),('AI','ariali'),('BI','arialbi')]:
    pdfmetrics.registerFont(TTFont(nm,'C:/Windows/Fonts/'+typ+'.ttf'))
pdfmetrics.registerFontFamily('S',normal='S',bold='SB',italic='SI',boldItalic='SBI')
pdfmetrics.registerFontFamily('A',normal='A',bold='B',italic='AI',boldItalic='BI')
pdfmetrics.registerFontFamily('B',normal='B',bold='B',italic='BI',boldItalic='BI')
C=colors.HexColor
styles={'title':('B',19.2,navy,1,7),'tag':('B',9.4,teal,0,9),'h':('B',14,teal,9,3),'h2':('B',11.4,navy,6,2),'cap':('B',10,navy,6,2),'p':('S',10.6,'#1d2831',0,5),'ref':('S',9.7,'#1d2831',0,4),'note':('A',9.2,muted,2,6),'eq':('S',10.6,teal,2,5)}
class Numbered(Paragraph):
    def draw(self):
        cv=self.canv
        cv.saveState();cv.setFillColor(C('#687a84'));cv.setFont('A',7.0)
        for i in range(len(self.blPara.lines)):
            cv.curline=getattr(cv,'curline',0)+1
            cv.drawRightString(-14,self.height-self.style.fontSize-i*self.style.leading,str(cv.curline))
        cv.restoreState()
        super().draw()
def pdf(seq,path,label,number=False):
    left=69 if number else 52
    doc=SimpleDocTemplate(str(path),pagesize=A4,leftMargin=left,rightMargin=49,topMargin=49,bottomMargin=48,title=seq[0][1],author='',pageCompression=1)
    def running(c,doc):
        c.saveState();c.setFont('B',8.4);c.setFillColor(C(teal))
        c.drawString(left+6,811,label)
        c.setFont('A',8.2);c.setFillColor(C(muted));c.drawRightString(A4[0]-55,811,'ERVs in trophoblast stem cells')
        c.setStrokeColor(C(line));c.setLineWidth(.6)
        for y in [803,42]:c.line(left+6,y,A4[0]-55,y)
        c.setFont('A',8);c.drawString(left+6,27,'Comparative genomics');c.setFont('B',8.5);c.drawRightString(A4[0]-55,27,str(doc.page));c.restoreState()
    flow=[]
    for k,s in seq:
        if k=='table':
            data=[]
            for j,r in enumerate(s):
                cells=[]
                for i,v in enumerate(r):
                    sty=ParagraphStyle('Cell',fontName='B' if not j else 'A',fontSize=8.5,leading=11.2,alignment=0 if i==0 else 2,textColor=C('#192c3a'))
                    cells.append(Paragraph(html.escape(v),sty))
                data.append(cells)
            t=Table(data,colWidths=dimensions(s,doc.width-12),repeatRows=1,spaceBefore=3,spaceAfter=5,hAlign='LEFT')
            t.setStyle(TableStyle([('LINEABOVE',(0,0),(-1,0),.9,C(navy)),('LINEBELOW',(0,0),(-1,0),.65,C(navy)),('LINEBELOW',(0,-1),(-1,-1),.7,C(navy)),('VALIGN',(0,0),(-1,-1),'MIDDLE'),('LEFTPADDING',(0,0),(-1,-1),4),('RIGHTPADDING',(0,0),(-1,-1),4),('TOPPADDING',(0,0),(-1,-1),3.7),('BOTTOMPADDING',(0,0),(-1,-1),3.7)]))
            flow.append(t);continue
        font,size,col,bef,aft=styles[k]
        if label.startswith("INTERNAL"):
            size*=0.98 if k!="note" else 0.95
            aft=max(aft-0.8,0)
        lead=size*(2 if number and k not in ('title','h','h2','tag') else 1.28 if k in ('title','h','h2') else 1.4)
        st=ParagraphStyle(k,fontName=font,fontSize=size,leading=lead,textColor=C(col),spaceBefore=bef,spaceAfter=aft,keepWithNext=k in ('title','h','h2','tag','cap'),allowWidows=0,allowOrphans=0,alignment=1 if k=='eq' else 0,leftIndent=18 if k=='ref' else 0,firstLineIndent=-18 if k=='ref' else 0)
        flow.append((Numbered if number else Paragraph)(rich(s),st))
    doc.build(flow,onFirstPage=running,onLaterPages=running)
def elem(name,**attrs):
    n=OxmlElement('w:'+name)
    for k,v in attrs.items():n.set(qn('w:'+k),str(v))
    return n
def word(seq,path,main=True):
    d=docx.Document()
    d.core_properties.author=''; d.core_properties.title=seq[0][1]
    sec=d.sections[0];sec.page_height=Mm(297);sec.page_width=Mm(210)
    sec.left_margin=Mm(26);sec.right_margin=Mm(21);sec.top_margin=Mm(21);sec.bottom_margin=Mm(20)
    if main:
        ln=elem('lnNumType',restart='continuous',countBy=1,distance=260)
        sec._sectPr.insert_element_before(ln,'w:pgNumType','w:cols','w:docGrid')
    normal=d.styles['Normal']
    normal.font.name='Georgia';normal.font.size=Pt(11 if main else 10.5)
    normal.paragraph_format.line_spacing=2.0 if main else 1.22
    normal.paragraph_format.widow_control=True
    normal.paragraph_format.space_after=Pt(4)
    head=sec.header.paragraphs[0]
    r=head.add_run('MOBILE DNA     /     RESEARCH ARTICLE' if main else 'MOBILE DNA     /     COVER LETTER')
    r.font.name='Arial';r.bold=True;r.font.size=Pt(8);r.font.color.rgb=RGBColor.from_string(teal[1:])
    foot=sec.footer.paragraphs[0];foot.alignment=ALIGN.RIGHT
    foot._p.append(elem('fldSimple',instr='PAGE'))
    for k,s in seq:
        if k=='table':
            t=d.add_table(rows=len(s),cols=len(s[0]));t.alignment=WD_TABLE_ALIGNMENT.CENTER;t.autofit=False
            wd=dimensions(s,163)
            for i,width in enumerate(wd):t.columns[i].width=Mm(width)
            borders=elem('tblBorders')
            for n in ('top','bottom'):borders.append(elem(n,val='single',sz=7,color='323D46'))
            t._tbl.tblPr.append(borders)
            for j,row in enumerate(t.rows):
                tr=row._tr.get_or_add_trPr()
                tr.append(elem('cantSplit'))
                if j==0:tr.append(elem('tblHeader'))
                for i,cell in enumerate(row.cells):
                    cell.width=Mm(wd[i])
                    if j==0:
                        bd=elem('tcBorders');bd.append(elem('bottom',val='single',sz=5,color='323D46'))
                        cell._tc.get_or_add_tcPr().append(bd)
                    p=cell.paragraphs[0];p.alignment=ALIGN.LEFT if i==0 else ALIGN.RIGHT
                    pf=p.paragraph_format;pf.line_spacing=1.15;pf.space_after=Pt(3);pf.space_before=Pt(3)
                    pf.keep_with_next=j<len(s)-1
                    r=p.add_run(s[j][i]);r.font.name='Arial';r.font.size=Pt(8.5);r.bold=not j
            continue
        p=d.add_paragraph(style={'h':'Heading 1','h2':'Heading 2'}.get(k,'Normal'))
        f,z,cl,bef,aft=styles[k]
        pf=p.paragraph_format;pf.space_before=Pt(bef);pf.space_after=Pt(aft)
        pf.keep_with_next=k in ('title','tag','h','h2','cap')
        pf.line_spacing=2.0 if main else 1.22
        if k=='eq':p.alignment=ALIGN.CENTER
        if k=='ref':pf.left_indent=Pt(19);pf.first_line_indent=Pt(-19)
        for v,it in runs(s):
            for token in re.split(r'([NHMO]_s\b|\br[ECB]{2}\b)',v):
                if not token:continue
                sub=re.fullmatch(r'([NHMO]_s|r[ECB]{2})',token)
                for j,part in enumerate([token[0],token[1:].strip('_')] if sub else [token]):
                    r=p.add_run(part);r.bold=f=='B';r.italic=it;r.font.name='Georgia' if f=='S' else 'Arial'
                    r.font.size=Pt(11 if main and k=='p' else z);r.font.color.rgb=RGBColor.from_string(cl[1:]);r.font.subscript=bool(j)
    d.save(path)
def figure_page(fig,i,full,article):
    # Keep vector content at its delivery size and add the caption for readers.
    buffer=io.BytesIO()
    from reportlab.pdfgen import canvas
    c=canvas.Canvas(buffer,pagesize=A4,invariant=True,initialFontName='A')
    width,height=A4
    x=(width-fig[0].rect.width)/2
    c.setFont('B',8.4);c.setFillColor(C(teal));c.drawString(x,811,'MOBILE DNA    /    FIGURES')
    c.setFont('A',8.2);c.setFillColor(C(muted));c.drawRightString(width-x,811,'ERVs in trophoblast stem cells')
    c.setStrokeColor(C(line));c.setLineWidth(.6)
    for y in [803,42]:c.line(x,y,width-x,y)
    c.setFont('A',8);c.drawString(x,27,'Comparative genomics');c.setFont('B',8.5);c.drawRightString(width-x,27,str(len(full)+1))
    j=next(idx for idx,(k,v) in enumerate(article) if k=='cap' and v.startswith(f'Fig. {i}.'))
    title=article[j][1].split('. ',2)[2]
    c.setFillColor(C(teal));c.setFont('B',10);c.drawString(x,775,f'FIGURE {i}')
    style=ParagraphStyle('figpage',fontName='B',fontSize=14.5,leading=18,textColor=C(navy))
    p=Paragraph(rich(title),style)
    w,h=p.wrap(width-2*x,50)
    p.drawOn(c,x,764-h)
    top=height-764+h+18
    start=height-top-fig[0].rect.height-18
    c.setStrokeColor(C(line));c.line(x,start+6,width-x,start+6)
    p=Paragraph(rich(article[j+1][1]),ParagraphStyle('legend',fontName='S',fontSize=10.4,leading=15,textColor=C(navy)))
    w,h=p.wrap(width-2*x,225)
    assert start-h>47
    p.drawOn(c,x,start-h)
    c.save()
    with fitz.open(stream=buffer.getvalue(),filetype='pdf') as root:
        page=root[0]
        page.show_pdf_page(fitz.Rect(x,top,width-x,top+fig[0].rect.height),fig,0)
        full.insert_pdf(root)
def combine(article):
    full=fitz.open(); toc=[]
    for nm,tit in [('Mobile_DNA.pdf','Research article')]+[(f'Figure_{n}.pdf',f'Figure {n}. '+k) for n,k in enumerate(['Regional association','Matched comparison','Alternate panels','Evolutionary evidence'],1)]+[('Additional_file_1.pdf','Technical supplement')]:
        with fitz.open(out/nm) as d:
            start=len(full)+1;toc.append([1,tit,start])
            if nm=='Mobile_DNA.pdf':
                l=0
                for kind,section in article:
                    if kind=='h':
                        for j in range(l,len(d)):
                            if any(b['type']==0 and any(any(s['text'].strip()==section and s['size']>13 for s in a['spans']) for a in b['lines']) for b in d[j].get_text('dict')['blocks']):
                                toc.append([2,section,j+1]);l=j;break
            if nm.startswith("Figure_"):figure_page(d,int(nm[7]),full,article)
            else:full.insert_pdf(d)
    full.set_toc(toc);full.set_metadata({'title':article[0][1],'subject':'Research article, figures and technical supplement'})
    full.save(out/'Full_manuscript.pdf',garbage=4,deflate=True);full.close()
def main():
    a=parse('\n'.join(source('paper'+str(i)) for i in range(1,5)))
    pdf(a,out/'Mobile_DNA.pdf','MOBILE DNA    /    RESEARCH ARTICLE',True)
    word(a,out/'Mobile_DNA.docx')
    pdf(parse(supplement()),out/'Additional_file_1.pdf','ADDITIONAL FILE 1    /    TECHNICAL SUPPLEMENT')
    combine(a)
if __name__=='__main__':main()
