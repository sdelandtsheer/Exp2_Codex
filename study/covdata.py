"""Additional public covariates. Retain source provenance and pin first local bytes."""
import run_exp2 as engine, urllib.request, ssl, certifi, shutil, concurrent.futures, gzip
from pathlib import Path
out=Path('covariates')
out.mkdir(exist_ok=True)
urls={}
for sp,b in engine.BUILD.items():
    urls[sp+'mask.gz']=f'https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/{b}-blacklist.v2.bed.gz'
    urls[sp+'umap.gz']=f'https://bismap.hoffmanlab.org/raw/{b}/k100.umap.bed.gz'
    urls[sp+'.2bit']=engine.UCSC+f'{b}/bigZips/{b}.2bit'
def download(k):
    u=urls[k]
    p=out/k
    tmp=out/(k+'.tmp')
    pin=out/(k+'.sha256')
    if pin.exists():
        assert pin.read_text().strip()==engine.digest(p)
        return
    for attempt in range(2):
        try:
            ctx=ssl.create_default_context(cafile=certifi.where())
            with urllib.request.urlopen(u,context=ctx,timeout=100) as r,tmp.open('wb') as f:
                assert r.url.startswith('https:')
                shutil.copyfileobj(r,f,1<<20)
                if r.headers.get('Content-Length'): assert tmp.stat().st_size==int(r.headers['Content-Length'])
            if k.endswith('gz'):
                with gzip.open(tmp,'rb') as f:
                    print(k,f.readline()[:100],flush=True)
                    while f.read(1<<20): pass
            else:
                with tmp.open('rb') as f: assert f.read(4).hex() in ('1a412743','4327411a') and tmp.stat().st_size>650000000
            tmp.replace(p)
            engine.atomic(pin,engine.digest(p))
            print(engine.stamp(),k,u,p.stat().st_size,pin.read_text(),flush=True)
            return
        except Exception as e: print(engine.stamp(),k,u,repr(e),flush=True)
with concurrent.futures.ThreadPoolExecutor(3) as pool:
    list(pool.map(download,urls))
