"""Validate all text boxes and render review sheets using local PDFs."""
from pathlib import Path
import pymupdf as fitz
from PIL import Image,ImageOps,ImageDraw
import json
out=Path('review_pdf');out.mkdir(exist_ok=True)
for path in list(Path('final').glob('*.pdf'))+list(Path('final/figures').glob('*.pdf')):
    with fitz.open(path) as pdf:
        pages=[];warnings=[]
        for i,p in enumerate(pdf):
            spans=[s for b in p.get_text('dict')['blocks'] for l in b.get('lines',[]) for s in l['spans']]
            assert spans and not any('�' in s['text'] for s in spans)
            for s in spans:
                x,y,r,b=s['bbox']
                if x<0 or y<0 or r>p.rect.width+.2 or b>p.rect.height+.2 or (p.rect.height>800 and b>798 and y<806):warnings.append((i+1,s['text'][:25],s['bbox']))
            pix=p.get_pixmap(matrix=fitz.Matrix(.65,.65),alpha=False)
            im=Image.frombytes('RGB',(pix.width,pix.height),pix.samples)
            pages.append(im)
        if len(pages)>1:
            for n in range(0,len(pages),6):
                sheet=Image.new('RGB',(3*(im.width+6),2*(im.height+6)),'#B3BAC0')
                for i,p in enumerate(pages[n:n+6]):sheet.paste(p,(i%3*(im.width+6),i//3*(im.height+6)))
                sheet.save(out/(path.stem+str(n)+'.png'))
        print(path,len(pdf),'warnings',warnings[:6])
