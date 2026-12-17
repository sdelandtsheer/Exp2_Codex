"""Check the first fresh full run, execute frozen independent audit and reproduce offline."""
from pathlib import Path
import run_exp2 as eng
import sys, time, subprocess, csv, json, shutil, os
def read(p): return json.loads(p.read_text(encoding='utf-8'))
r=sorted(Path('runs').glob('2*'))[-1]
for i in range(1440):
    if (r/'integrity.tsv').exists():break
    time.sleep(10)
print(r,(r/'events.jsonl').read_text(),read(r/'decision.json'),flush=True)
d=read(r/'decision.json')
assert d['expanded'] and (r/'contrast.json').exists()
assert len(read(r/'sources.json'))==22 and all(i['matches_initial_snapshot'] for i in read(r/'sources.json').values())
def verify(p):
    for line in csv.DictReader((p/'integrity.tsv').open(),delimiter='\t'):
        assert eng.digest(p/line['file'])==line['sha256']
verify(r)
shutil.copyfile(r/'REPORT.md','final/REPORT.md')
a=Path('audit')
a.mkdir()
shutil.copytree(r,a/'analysis')
verify(a/'analysis')
shutil.copy('validation.py',a)
(a/'cache').mkdir()
for k in ['hH3K27ac','mH3K27ac','hH3K4me1','mH3K4me1']:
    shutil.copy('cache/'+k,a/'cache')
    assert eng.digest(a/'cache'/k)==eng.REFERENCE_SHA256[k]
with (a/'validation.log').open('w') as f:
    subprocess.run([sys.executable,'validation.py'],cwd=a,stdout=f,stderr=subprocess.STDOUT,check=True)
print(read(a/'specificity.json')['peak_sharing'],flush=True)
os.environ['EXP2_OFFLINE']='1'
def replay(path,empty):
    p=Path(path)
    p.mkdir()
    shutil.copy('run_exp2.py',p)
    if not empty:
        (p/'cache').mkdir()
        for k in eng.FILES:
            (p/'cache'/k).hardlink_to(eng.CACHE/k)
    rc=subprocess.run([sys.executable,'run_exp2.py'],cwd=p).returncode
    t=next((p/'runs').iterdir())
    print(t,rc,(t/'events.jsonl').read_text(),read(t/'decision.json'),flush=True)
    assert (t/'REPORT.md').stat().st_size>100 and rc==(2 if empty else 0)
    if empty: assert not read(t/'decision.json')['benchmark']
    else:
        verify(t)
        checks=[]
        for f in r.iterdir():
            if f.suffix not in ('.json','.tsv') or f.name in ['environment.json','sources.json','decision.json','integrity.tsv']:continue
            checks.append(dict(file=f.name,first=eng.digest(f),second=eng.digest(t/f.name)))
        eng.table(Path('reproduction.tsv'),checks)
        assert all(c['first']==c['second'] for c in checks)
replay('offline_failure',True)
replay('replicate',False)
