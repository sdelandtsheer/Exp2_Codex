"""Audit assemblies, record dated public chain and gap/annotation retrievals."""
from pathlib import Path
import run_exp2 as engine,concurrent.futures,ssl,certifi,urllib.request,shutil,gzip
D=Path('branches')
D.mkdir(exist_ok=True)
ctx=ssl.create_default_context(cafile=certifi.where())
def chain(a,b):
    name=a+'To'+b[0].upper()+b[1:]+'.over.chain.gz'
    return name,engine.UCSC+a+'/liftOver/'+name
outgroups={'hg38':['rheMac10','calJac3','mm10','canFam3'],'mm10':['rn6','cavPor3','hg38','canFam3']}
def sources():
    urls={}
    for a,gg in outgroups.items():
        for i,b in enumerate(gg):
            if i>0: urls.update([chain(a,b)])
            urls.update([chain(b,a)])
            if b not in outgroups:
                for t in ['gap','rmsk']:
                    urls[b+'_'+t+'.gz']=engine.UCSC+b+'/database/'+t+'.txt.gz'
    return urls
def fetch(item):
    key,url=item
    f=D/key
    if f.exists():return
    temp=D/(key+'.part')
    try:
        with urllib.request.urlopen(url,timeout=140,context=ctx) as r,temp.open('wb') as w:
            assert r.url.startswith('https:')
            shutil.copyfileobj(r,w,1<<20)
        with gzip.open(temp,'rb') as g:
            first=g.readline().split()
            assert first[0]==b'chain' if 'chain.' in key else len(first)>=8
            while g.read(1<<20):pass
        temp.rename(f)
        print(engine.stamp(),key,url,f.stat().st_size,engine.digest(f),flush=True)
    except Exception as e: print(engine.stamp(),key,url,repr(e),flush=True)
if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(2) as pool:list(pool.map(fetch,sources().items()))
