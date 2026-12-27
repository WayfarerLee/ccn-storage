"""Create a scratch compressed graph from the public 767-record model."""
from pathlib import Path
import sys, csv, json
import numpy as np
P=Path(__file__).resolve().parent
R=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else P.parent/'ccn-review-verified'
sys.path.insert(0,str(R))
from ccn.data import IDS
from ccn.conflict import leaves
from ccn.graph import graph
def rows(p):return list(csv.DictReader(p.open(encoding='utf-8-sig')))
G=graph().astype(int);found,anchor=leaves()
names=json.loads((R/'certificates/minimum_groups.json').read_text(encoding='utf-8-sig'))[0]['clique']
I=[IDS.index(t) for t in names]; A=[I.index(i) for i in anchor]
_,u=np.unique(G,axis=0,return_inverse=True)
u=u.ravel();U=list(u[I])+[i for i in range(172) if i not in u[I]]
cls=np.array([U.index(j)for j in u])
rep=[list(cls).index(j) for j in range(172)]
C=np.eye(172,dtype=int)[cls]; W=C.T@G@C
assert W.sum()==201324 and not W.diagonal().any()
D=[]
for branch in [('T0752',),('T0798','T0681'),('T0798','T0738')]:
 d=found[branch];dom=[sorted(A[h]for h in d[j]) for j in rep]
 D.append(dom);print('domain',branch,sum(len(v)==1 for v in dom))
for j in range(172):
 assert not W[j,j] and all(sorted(A[h]for h in found[branch][v])==D[bi][j] for bi,branch in enumerate([('T0752',),('T0798','T0681'),('T0798','T0738')])for v in np.where(cls==j)[0])
alloc=rows(R/'followup/isolation/witnesses_12_15.csv')
assert list(IDS)==[r['target_id'] for r in alloc]
start={}
for k in range(12,16):
 x=[int(alloc[j]['color'+str(k)])-1 for j in rep]
 y=[int(alloc[j]['group'+str(k)])-1 for j in I]
 assert [x[j] for j in cls]==[int(r['color'+str(k)])-1 for r in alloc]
 assert [y[x[j]]for j in cls]==[int(r['group'+str(k)])-1 for r in alloc]
 assert x[:48]==list(range(48))
 start[k]=(x,y)
with (P/'model.txt').open('w')as f:
 for a in W:print(*a,file=f)
 for d in D:
  for a in d:print(len(a),*a,file=f)
 for k in start:
  for a in start[k]:print(*a,file=f)
(P/'classes.json').write_text(json.dumps(dict(ids=list(IDS),cls=cls.tolist(),names=names)),encoding='utf8')
