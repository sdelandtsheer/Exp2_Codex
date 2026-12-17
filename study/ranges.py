"""Resume the two reference files with checked HTTP ranges, then compare UCSC MD5."""
import certifi,ssl,urllib.request,concurrent.futures,hashlib,time,re,shutil
import run_exp2 as engine
from pathlib import Path
C=Path('covariates')
ctx=ssl.create_default_context(cafile=certifi.where())
def resume(sp):
    p=C/(sp+'.2bit')
    q=C/(sp+'.2bit.tmp')
    b=engine.BUILD[sp]
    u=f'https://hgdownload.cse.ucsc.edu/goldenPath/{b}/bigZips/{b}.2bit'
    z=C/(sp+'.resume')
    md5=(C/(sp+'.md5')).read_text().strip()
    if not p.exists():
        if not z.exists():shutil.copyfile(q,z)
        total=10**10
        while z.stat().st_size<total:
            start=z.stat().st_size
            if hashlib.file_digest(z.open('rb'),'md5').hexdigest()==md5:break
            req=urllib.request.Request(u,headers={'Range':f'bytes={start}-{start+16777215}'})
            with urllib.request.urlopen(req,timeout=125,context=ctx) as r:
                assert r.status==206,(u,r.status)
                a,b1,total=map(int,re.findall('[0-9]+',r.headers['Content-Range']))
                assert a==start
                chunk=r.read()
                assert len(chunk)==b1-start+1
                with z.open('ab') as out:out.write(chunk)
                print(engine.stamp(),sp,z.stat().st_size,total,flush=True)
        assert hashlib.file_digest(z.open('rb'),'md5').hexdigest()==md5
        z.rename(p)
    assert hashlib.file_digest(p.open('rb'),'md5').hexdigest()==md5
    engine.atomic(p.with_suffix('.2bit.sha256'),engine.digest(p))
    print(engine.stamp(),u,md5,engine.digest(p),flush=True)
with concurrent.futures.ThreadPoolExecutor(2) as pool:list(pool.map(resume,'hm'))
