import ssl, certifi, urllib.request, re,hashlib
import run_exp2 as engine
from pathlib import Path
ctx=ssl.create_default_context(cafile=certifi.where())
p=Path('covariates')
for sp,b in engine.BUILD.items():
    url=engine.UCSC+b+'/bigZips/md5sum.txt'
    try:
        lines=urllib.request.urlopen(url,context=ctx,timeout=40).read().decode().splitlines()
        md5=next(l.split()[0] for l in lines if l.endswith('/'+b+'.2bit') or l.endswith(' '+b+'.2bit'))
        print(url,b,md5)
        (p/(sp+'.md5')).write_text(md5)
    except Exception as e: print(url,repr(e))
    try:
        url=engine.UCSC+b+'/liftOver/'
        links=re.findall('href="([^"]+chain.gz)"',urllib.request.urlopen(url,context=ctx,timeout=40).read().decode())
        print(url,[k for k in links if any(t in k for t in ['CalJac','CavPor','CanFam','Hg38','Mm10','RheMac10','Rn6'])])
    except Exception as e: print(url,repr(e))
    for f in p.glob(sp+'.2bit*'):
        print(f,f.stat().st_size,f.open('rb').read(12).hex())
