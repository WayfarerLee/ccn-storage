"""From a clean checkout, reproduce and compare both studies. See README_KO.md."""
import os,sys,subprocess,platform,hashlib,json
from pathlib import Path
from importlib.metadata import version
ROOT=Path(__file__).resolve().parents[1]
def main():
    if not __debug__:raise SystemExit("Disable Python -O")
    if sys.argv[1:] not in ([],['--tables-only']):raise SystemExit("Only --tables-only is optional.")
    short=bool(sys.argv[1:])
    for var in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[var]='1'
    os.environ['PYTHONUTF8']='1'
    steps=[['tools/hashes.py','--check'],['-m','ccn.claims']]
    if not short:steps += [['followup/sequence/review.py','--regenerate'],['followup/random/review.py']]
    steps += [['followup/tables.py']]
    rep={'status':'running','tables_only':short,'python':platform.python_version(),
         'manifest':hashlib.sha256((ROOT/'SHA256SUMS.txt').read_bytes().replace(b'\r\n',b'\n')).hexdigest(),
         'versions':{} if short else {x:version(x)for x in ('numpy','scipy')},'steps':[]}
    path=ROOT/'results'/('integrated_tables.json'if short else 'integrated.json')
    path.parent.mkdir(exist_ok=True)
    def write():path.write_text(json.dumps(rep,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
    write()
    for cmd in steps:
        print('>>> python -B',' '.join(cmd),flush=True)
        t=subprocess.run([sys.executable,'-B',*cmd],cwd=ROOT)
        rep['steps'].append({'command':cmd,'returncode':t.returncode})
        if t.returncode:
            rep['status']='failed';write();raise SystemExit(t.returncode)
        write()
    rep['status']='pass';write()
    print('PASS tables only' if short else 'PASS both studies, 5500 trials, Tables 4.40-4.48',flush=True)
if __name__=='__main__':main()
