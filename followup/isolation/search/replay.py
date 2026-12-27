"""Rebuild the selected upper bounds in an empty, separate local directory.
python -B replay.py REPOSITORY EMPTY_SCRATCH [compiler (cl, g++ or clang++)]
Use the frozen public CCN commit 494c0a5741fb46b20cc73165edf4ada96b716210.
"""
from pathlib import Path
import subprocess, sys, os, shutil, csv
P=Path(__file__).resolve().parent
r=Path(sys.argv[1]).resolve()
work=Path(sys.argv[2]).resolve()
cc=sys.argv[3] if len(sys.argv)>3 else ('cl' if os.name=='nt' else 'g++')
work.mkdir(parents=True,exist_ok=True)
if any(work.iterdir()):raise ValueError('Scratch must be empty')
for name in ['solve.cpp','prepare.py','choose.py','audit.py']:
 shutil.copyfile(P/name,work/name)
def cmd(args,log=None):
 proc=subprocess.run(args,cwd=work,check=True,stdout=(subprocess.PIPE if log else None))
 if log:(work/log).write_bytes(proc.stdout)
exe=work/('search.exe'if os.name=='nt'else'search')
cmd([sys.executable,'-B','prepare.py',str(r)])
if Path(cc).stem.lower()=='cl':
 cmd([cc,'/nologo','/O2','/EHsc','/std:c++17','/utf-8','solve.cpp','/Fe:search.exe'])
else:
 cmd([cc,'-O3','-std=c++17','solve.cpp','-o',str(exe)])
for args in [('run',12,14,982731,65,80000),('sa2',12,14,852641,65,190000,2),('low1',2,11,5319261,220,260000)]:
 cmd([str(exe)]+list(map(str,args)),args[0]+'.log')
cmd([sys.executable,'-B','choose.py',str(r)])
cmd([sys.executable,'-B','audit.py',str(r)])
for f in ['witnesses_12_15.csv','witnesses_5_11.csv']:
 reference = (P.parent if f == "witnesses_5_11.csv" else P) / f
 if reference.read_bytes().replace(b"\r\n", b"\n")!=(work/f).read_bytes().replace(b"\r\n", b"\n"):
  raise ValueError('Different witness bytes: '+f)
 print('PASS identical regenerated CSV (LF normalized)',f)
