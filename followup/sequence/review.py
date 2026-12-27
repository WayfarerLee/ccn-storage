"""Portable, offline replay of the sequential study; all writes use a temporary copy."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile, ZipInfo

HERE = Path(__file__).resolve().parent
NAME = 'ccn-storage-3c6763fdda568a391aeff0b4734d389576505b3e'
SRC, CALC = '00_source', '01_paths'
SUBSET = 'ad1c73301baa8277dc7026714b2ca6909881a0c79134a79be06fe1d51fb537ee'

def require(ok, why):
    if not ok:
        raise ValueError(why)

def lf(path):
    return path.read_bytes().replace(b'\r\n', b'\n')

def digest(b):
    return hashlib.sha256(b).hexdigest()

def snapshot(repo):
    spec = json.loads((HERE/'inputs.json').read_text(encoding='utf-8-sig'))
    raw = io.BytesIO()
    with ZipFile(raw, 'w') as bundle:
        for key, value in sorted(spec.items(), key=lambda item:list(spec).index(item[0])):
            path = (repo/key).resolve()
            require(repo in path.parents, key)
            b = lf(path)
            require(digest(b)==value, 'wrong source file: '+key)
            entry = ZipInfo(NAME+'/'+key)
            entry.create_system = 0
            entry.external_attr = 0o600 << 16
            bundle.writestr(entry, b)
    require(digest(raw.getvalue()) == SUBSET, 'frozen input set')
    print('PASS source fingerprints', len(spec), flush=True)
    return raw.getvalue()

def prep(work, archive, generate):
    for section in (SRC,CALC):
        dest = work/section
        dest.mkdir()
        for item in (HERE/section).iterdir():
            if item.suffix=='.py' or (not generate and item.suffix in ('.csv','.json')):
                (dest/item.name).write_bytes(lf(item))
    (work/SRC/(NAME+'.zip')).write_bytes(archive)

def execute(folder, cmd, checking=True):
    env = dict(os.environ, PYTHONUTF8='1', PYTHONHASHSEED='0', OPENBLAS_NUM_THREADS='1',
               OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1')
    res = subprocess.run([sys.executable, '-B','-X','utf8', *cmd], cwd=folder,
                         env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, encoding='utf8')
    if res.returncode or (checking and 'PASS' not in res.stdout):
        raise RuntimeError((cmd[0],res.returncode,res.stdout[-2500:]))
    print(('PASS ' if checking else 'Generated ')+cmd[0], flush=True)
    for msg in res.stdout.splitlines():
        if msg.startswith('PASS') or 'tie' in msg:
            print(' ',msg,flush=True)

def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def summary(work):
    with ZipFile(work/SRC/(NAME+'.zip')) as z:
        s = csv.DictReader(io.StringIO(z.read(NAME+'/certificates/allocations/minimum.csv').decode('utf-8-sig')))
        sizes = sorted(Counter(row['K49'] for row in s).values())
    require(len(sizes)==49 and sum(sizes)==767, 'K49 start')
    p=work/CALC
    b=read(p/'movement_bounds.csv')
    require([int(v['K']) for v in b]==list(range(48,0,-1)), 'K coverage')
    states={(v['path'],int(v['K'])):v for v in read(p/'paths.csv')}
    for v in b:
        k=int(v['K'])
        base=sum(sizes[:49-k])
        expected=base+(1 if k>=18 else 2)
        require([int(v['plain_lb']),int(v['lb']),int(v['upper']),int(states['hub',k]['cum_total'])]
                ==[base,expected,expected,expected],('summary',k))
    row=states['stop23',23]
    require([int(row[f]) for f in ('cum_parent','cum_inner','initial_I','final_cells','final_I')]
            ==[41,0,151,48,0], 'stop23')
    print('PASS 48 movement minima. K23 fixed transfers: 41 moves, 151 pre-isolation pairs, 48 cells, 0 final pairs.',flush=True)

def replay(work,archive,generate):
    print('Regenerating from root inputs' if generate else 'Checking archived results',flush=True)
    prep(work,archive,generate)
    if generate:
        execute(work/SRC,['regenerate.py'],False)
        for name in ['lower','paths','align23','target23','trade','cap23','trace','check_target']:
            execute(work/CALC,[name+'.py'],False)
    summary(work)
    jobs=[(SRC,['verify_baseline.py']),(CALC,['alternate_proof.py']),(CALC,['check_paths.py']),
          (CALC,['check_target.py','--check']),(CALC,['check_cap23.py']),(CALC,['trace.py','--check'])]
    with ThreadPoolExecutor(max_workers=2) as pool:
        tasks=[pool.submit(execute,work/dir_,cmd) for dir_,cmd in jobs]
        for task in tasks:
            task.result()
    if generate:
        reports=[f for part in [SRC,CALC] for f in (HERE/part).iterdir() if f.suffix in {'.csv','.json'}]
        changed=[f.name for f in reports if lf(f)!=lf(work/f.parent.name/f.name)]
        print('Comparison after LF normalization:',len(reports)-len(changed),'of',len(reports),'identical. Differences:',changed,flush=True)
        require(len(reports)==26 and not changed,'regenerated output differs from archived result')

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--regenerate',action='store_true',help='also generate all study results in a fresh temporary directory and verify them')
    parser.add_argument('--root',type=Path,default=HERE.parents[1],help='repository root if testing from a separate directory')
    args=parser.parse_args()
    require(__debug__, 'Do not disable assertions')
    repo=args.root.resolve()
    source=snapshot(repo)
    execute(repo,['-c',"from ccn.conflict import lower; values=[lower(k) for k in range(22,27)]; assert values==[66,56,48,42,36]; print('PASS 48-cell comparison bounds',values)"])
    for gen in [False,True] if args.regenerate else [False]:
        with TemporaryDirectory(prefix='sequence_') as scratch:
            replay(Path(scratch),source,gen)
    print('PASS public sequential study. Model comparison only. No physical storage approval.')

if __name__=='__main__':
    main()

