import gzip,hashlib,urllib.request,json,certifi,ssl
from pathlib import Path
import run_exp2 as engine
u='https://api.github.com/repos/Boyle-Lab/Blacklist/contents/lists/hg38-blacklist.v2.bed.gz'
p=Path('covariates/hmask.gz')
q=p.with_suffix('.gz.tmp') if not p.exists() else p
data=q.read_bytes()
print(len(data),len(gzip.decompress(data)),engine.digest(q))
r=json.load(urllib.request.urlopen(u,context=ssl.create_default_context(cafile=certifi.where())))
print(u,r['sha'],r['size'])
assert r['sha']==hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()
if q!=p:q.rename(p)
engine.atomic(p.with_suffix('.gz.sha256'),engine.digest(p))
