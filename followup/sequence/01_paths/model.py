"""Frozen public inputs for the 49 to 1 retrospective experiment."""
from pathlib import Path
import csv, hashlib, io, itertools, json, zipfile
from collections import Counter,defaultdict
import numpy as np
from scipy.optimize import linear_sum_assignment

HERE=Path(__file__).resolve().parent
SRC=HERE.parent/'00_source'
COMMIT='3c6763fdda568a391aeff0b4734d389576505b3e'
NAME='ccn-storage-'+COMMIT
def need(c,what):
    if not c:raise ValueError(what)
def write(file,rows):
    with (HERE/file).open('w',encoding='utf-8-sig',newline='')as s:
        w=csv.DictWriter(s,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def local(f):
    with (SRC/f).open(encoding='utf-8-sig',newline='')as s:return list(csv.DictReader(s))
for f,h in [(NAME+'.zip','ad1c73301baa8277dc7026714b2ca6909881a0c79134a79be06fe1d51fb537ee'),('refinements.csv','27723b25f64cb024cb8f134858a8c0acaa4278b3a951474d793a5dda994e7a7e'),('K49.csv','eee34bcd9f082eb2d9780d17f477cc450618222a6b08a0da90dc8a33923c4a01'),('parent_proofs.csv','89fd8ccef4e62fc009304a13a78e9359e675d53b844c664899e02f74a45bb3d9')]:
    need(hashlib.sha256((SRC/f).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==h,f)
Z=zipfile.ZipFile(SRC/(NAME+'.zip'))
def read(f):
    return list(csv.DictReader(io.StringIO(Z.read(NAME+'/'+f).decode('utf-8-sig'))))
mat=read('data/materials.csv')
IDS=[r['id']for r in mat];N=len(IDS)
need(len(set(IDS))==N==767,'IDs')
def col(rows,name,key='id'):
    idx={r[key]:int(r[name])for r in rows}
    need(len(rows)==len(idx)==N,name)
    return np.array([idx[x]for x in IDS],int)
groups=[tuple(r['groups'].split(';'))for r in mat]
rules={}
for r in read('data/group_pairs.csv'):
    a,b=r['group_a'],r['group_b']
    rules[a,b]=rules[b,a]=['Compatible','Caution','Incompatible'].index(r['compatibility'])
M=np.zeros((N,N),np.int8)
for i in range(N):
    for j in range(i):
        M[i,j]=M[j,i]=max(rules[a,b]for a in groups[i]for b in groups[j])
E=M==2;C=M==1
need((E.sum(),C.sum())==(201324,138338),'graph')
I,J=np.where(np.triu(E));A,B=np.where(np.triu(C))
def icost(g):return int(np.sum(g[I]==g[J]))
def ccost(g):return int(np.sum(g[A]==g[B]))
def check(k,p,c):
    need(len(p)==len(c)==N and len(set(p))==k,(k,'parents'))
    need(len(set(c))==len(set(zip(p,c))) and icost(c)==0,(k,'separation'))
base=read('certificates/allocations/minimum.csv')
post=local('refinements.csv')
ref={k:(col(base,f'K{k}'),col(post,f'K{k}')) for k in range(1,50)}
base49=ref[49][0]
W=base49.copy()
need(W[IDS.index('T0752')]==42 and W[IDS.index('T0749')]==22,'initial IDs')
W[IDS.index('T0752')]=22
W[IDS.index('T0749')]=14
check(48,W,W)
need(icost(base49)==0 and sum(W!=base49)==2,'first move')
anchors=sorted(map(int,set(W)))
S={x:int(np.count_nonzero(W==x))for x in anchors}
H=max(S,key=S.get)
def weights(p):
    w=np.zeros((50,50),int)
    np.add.at(w,(p[I],p[J]),1)
    return w+w.T
D=weights(W)
need(np.all(D[np.ix_(anchors,anchors)]+np.eye(48)>0),'every cell pair has edge')
def matched(a,b):
    """Maximum overlap count with one-to-one relabelling."""
    x,ix=np.unique(a,return_inverse=True);y,iy=np.unique(b,return_inverse=True)
    m=np.zeros((len(x),len(y)),dtype=int);np.add.at(m,(ix,iy),1)
    h,t=linear_sum_assignment(-m)
    return int(m[h,t].sum()),{int(y[j]):int(x[i])for i,j in zip(h,t)}
def continued(old,cur):
    # First maximise parent overlap, then maximise unchanged cells within that tie.
    p,c=old;q,d=cur
    aa=sorted(set(p));bb=sorted(set(q))
    m=np.zeros((len(aa),len(bb)),dtype=int);h=m.copy()
    for i,x in enumerate(aa):
        for j,y in enumerate(bb):
            pick=(p==x)&(q==y)
            if not pick.any():continue
            m[i,j]=pick.sum()
            h[i,j]=matched(c[pick],d[pick])[0]
    i,j=linear_sum_assignment(-((N+1)*m+h))
    same=int(m[i,j].sum());fixed=int(h[i,j].sum())
    return N-same,same-fixed

