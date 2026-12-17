"""Fetch missing inputs via HTTPS with a public CA bundle and exact frozen hashes."""
import urllib.request,ssl,certifi,concurrent.futures,shutil,gzip,json,sys
import run_exp2 as core
from pathlib import Path
ctx=ssl.create_default_context(cafile=certifi.where())
ctx.load_default_certs()
def get(key):
    path=core.CACHE/key
    if path.exists():
        assert core.digest(path)==core.REFERENCE_SHA256[key]
        return
    url=core.FILES[key]
    out=path.with_suffix('.transfer')
    try:
        with urllib.request.urlopen(url,timeout=140,context=ctx) as source, out.open('wb') as f:
            assert source.url.startswith("https:")
            shutil.copyfileobj(source,f,1024*1024)
        assert core.digest(out)==core.REFERENCE_SHA256[key],("Hash mismatch",out.stat().st_size,core.digest(out))
        if url.endswith('.gz'):
            with gzip.open(out,'rb') as g:
                while g.read(1024*1024): pass
        out.replace(path)
        print(core.stamp(),key,url,path.stat().st_size,core.digest(path),flush=True)
    except Exception as e:
        print(core.stamp(),key,url,repr(e),flush=True)
with concurrent.futures.ThreadPoolExecutor(4) as pool:
    list(pool.map(get,core.FILES))
