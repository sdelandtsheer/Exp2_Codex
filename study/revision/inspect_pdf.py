from pathlib import Path
import pymupdf as fitz, docx,re,math,io,zipfile
from PIL import Image,ImageDraw
dir=Path('submission')
def preview(file,name,scale=.35,n=4):
    with fitz.open(file) as pdf:
        X=int(math.ceil(max(p.rect.width for p in pdf)*scale))+6;Y=int(math.ceil(max(p.rect.height for p in pdf)*scale))+8
        img=Image.new('RGB',(X*n,Y*math.ceil(len(pdf)/n)),'#d0dbe0')
        nums=[]
        for i,p in enumerate(pdf):
            a=p.get_pixmap(matrix=fitz.Matrix(scale,scale),alpha=False)
            im=Image.frombytes('RGB',(a.width,a.height),a.samples)
            img.paste(im,((i%n)*X+3,(i//n)*Y+4))
            txt=p.get_text()
            assert '\ufffd' not in txt
            for b in p.get_text('words'):
                if b[0]<0 or b[2]>p.rect.width+.5 or b[1]<0 or b[3]>p.rect.height+.5:print('outside',name,i+1,b)
                if name=='article' and b[2]<=63 and 47<b[1]<788 and b[4].isdigit():nums.append(int(b[4]))
            if name=='article':print(i+1, txt.split('\n')[4:6],txt.split('\n')[-2][:60])
        if nums:print('lines',len(nums),nums[:2],nums[-2:],nums==list(range(1,len(nums)+1)))
        img.save(name+'.png')
preview(dir/'Mobile_DNA.pdf','article',.415)
preview(dir/'Additional_file_1.pdf','supplement',.4,3)
f=fitz.open()
for n in range(1,5):
    with fitz.open(dir/f'Figure_{n}.pdf') as p:
        assert len(p)==1 and (dir/f'Figure_{n}.pdf').stat().st_size<10**7
        f.insert_pdf(p)
        print('fig',n,[x[3] for x in p[0].get_fonts()])
f.save('figs.pdf')
preview('figs.pdf','figures',1.26,2)
d=docx.Document(dir/'Mobile_DNA.docx')
assert len(d.tables)==2
print('docx paragraphs',len(d.paragraphs),'table sizes',[(len(t.rows),len(t.columns)) for t in d.tables])
with zipfile.ZipFile(dir/'Mobile_DNA.docx') as x:assert b'w:lnNumType' in x.read('word/document.xml')
with fitz.open(dir/'Full_manuscript.pdf') as x:print(x.get_toc())

