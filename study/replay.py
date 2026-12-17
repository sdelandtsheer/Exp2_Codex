"""Run from the root of a clean code archive. All external inputs are public."""
from pathlib import Path
import os,subprocess,sys,hashlib,shutil,json
import run_exp2 as engine
D=Path(__file__).resolve().parent
os.chdir(D)
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONUTF8='1')
def run(name,*args,cwd=D):
    print(engine.stamp(),name,*args,flush=True)
    subprocess.run([sys.executable,'-B',name+'.py',*args],check=True,cwd=cwd)
def main():
    if any(Path(k).exists() for k in ['audit','runs','replicate','final']):
        raise SystemExit('Extract a clean copy of Code.zip before starting a new analysis.')
    freeze=json.loads(Path('freeze.json').read_bytes())
    for file,k in [('run_exp2.py','engine'),('validation.py','validation')]:
        assert engine.digest(Path(file))==freeze[k+'_sha256']
    for d in ['final','cache','new_review/records']:Path(d).mkdir(exist_ok=True,parents=True)
    engine.atomic(Path('final/REPORT.md'),'Started '+engine.stamp()+'. No inference pending verification.')
    run('retrieve')
    for k,h in engine.REFERENCE_SHA256.items():assert engine.digest(Path('cache')/k)==h,k
    os.environ['EXP2_OFFLINE']='1'
    run('run_exp2')
    run('verify_run')
    run('independent')
    run('extensions/refits','--test')
    run('extensions/refits')
    run('extensions/check_tables')
    run('calibration/calibrate')
    run('calibration/verify')
    run('covdata')
    run('reference_qc')
    if not Path('covariates/hmask.gz').exists():run('mask_check')
    run('ranges')
    run('chain_data')
    import chain_data as chains
    for b in ['hg38','mm10']:chains.fetch((b+'_gap.gz',engine.UCSC+b+'/database/gap.txt.gz'))
    Path('branches/done').touch()
    import csv
    for r in csv.DictReader(Path('extra_inputs.tsv').open(encoding='utf-8'),delimiter='\t'):
        assert engine.digest(Path(r['path']))==r['sha256'],r['path']+' changed'
    run('ancestry')
    run('history_summary')
    run('matching')
    run('sensitivity')
    import ssl,certifi,urllib.request
    for pmc,n in [('PMC10113160','supplementaryFiles.zip'),('PMC10415281','varberg_supp.zip')]:
        url='https://www.ebi.ac.uk/europepmc/webservices/rest/'+pmc+'/supplementaryFiles'
        with urllib.request.urlopen(url,context=ssl.create_default_context(cafile=certifi.where()),timeout=180) as r,(D/'new_review'/'records'/n).open('wb') as f:
            shutil.copyfileobj(r,f)
    for name in ['supplement','loop_tables','derive']:
        run(name,name,cwd=D/'new_review')
    for name in ['benchmark_ids.tsv','stem_loops.tsv']:
        f=Path('new_review')/name
        assert hashlib.sha256(f.read_text(encoding='utf-8').encode()).hexdigest()==Path(str(f)+'.pin').read_text().strip()
    run('contacts')
    run('reconcile')
    run('typeset')
    run('inspect_pdf')
    print('Generated article and supplement in final/. Compare against the dated audit ledger.')
if __name__=='__main__':main()
