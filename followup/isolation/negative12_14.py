"""Tamper checks. Uses an in-memory copy. No change to the saved certificate."""
from pathlib import Path
from copy import deepcopy
import sys
from independent12_14 import tasks,verify_leaf
def rejected(label,task,expected):
    try:
        verify_leaf(task)
    except ValueError as err:
        if expected not in str(err):
            raise
        print('PASS rejected',label,str(err)[:155],flush=True)
        return
    raise RuntimeError('Should have rejected '+label)
tests=list(tasks(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve()))
a=deepcopy(tests[0]);a[-1]['limit']=0
rejected('zero group limit',a,'score violation')
a=deepcopy(tests[0]);a[-1]['scale']=0
rejected('zero weight scale',a,'scale and limit')
a=deepcopy(tests[0]);a[-1]['triples'][0][0]=-1
rejected('negative penalty',a,'invalid triple')
a=deepcopy(tests[0]);a[-1]['triples'][0][1]=a[-1]['triples'][0][2]
rejected('repeated triple vertex',a,'invalid triple')
a=deepcopy(tests[0]);a[-1]['weights']['T0001']+=10*a[-1]['limit']
rejected('inflated bundle weight',a,'score violation')
a=deepcopy(tests[3]);a[-2][0][0][1]=a[-2][0][0][0]
rejected('degenerate split',a,'bad branch split')
a=deepcopy(tests[-4])
a[-1]['limit']-=1
rejected('K12 unit-off limit',a,'score violation')
