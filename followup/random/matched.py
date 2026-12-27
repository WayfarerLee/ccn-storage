"""Post-hoc check: preserve the exact counts of records and cells at every recipient, permute only recipients of equal-size moving blocks."""
import numpy as np
import json,csv,random,sys,io
from collections import defaultdict,Counter
from check_trials import prepare, pair_counts
from pathlib import Path
P=Path(__file__).resolve().parent
def require(v,msg):
    if not v:raise ValueError(msg)
def measure(x,pool,mat):
    sample=pool[x['scope']][x['sample']]
    w=mat[np.ix_(sample,sample)]
    np.fill_diagonal(w,0)
    c=np.array(x['colors']);p=np.array(x['plan']);u=len(p)
    sizes=np.bincount(c);repl=p.copy()
    sets=defaultdict(list)
    for i,h in enumerate(p):
        if i!=h:sets[sizes[i]].append(i)
    rng=random.Random('fixed-load-v1|{}|{}|{}'.format(x['scope'],x['n'],x['rep']))
    for _,items in sorted(sets.items()):
        pp=p[items].tolist();rng.shuffle(pp);repl[items]=pp
    require(Counter(zip(p,sizes))==Counter(zip(repl,sizes))and np.count_nonzero(repl[c]!=c)==x['M'],'matched loads')
    pi,pc=pair_counts(w,repl[c])
    # Exact conditional expectations under all such permutations, by original-cell pair.
    probs=np.eye(u);corr=[]
    for items in sets.values():
        q=np.bincount(p[items],minlength=u)
        probs[items,:]=q/len(items)
        if len(items)>1:corr.append((items,float(q@(q-1))/(len(items)*(len(items)-1))))
    A=probs@probs.T
    for items,h in corr:A[np.ix_(items,items)]=h
    np.fill_diagonal(A,1)
    k=c[:,None]*u+c[None,:]
    def est(b):return float(A.ravel()@np.bincount(k[w==b],minlength=u*u))/2
    return dict(scope=x['scope'],n=x['n'],rep=x['rep'],fixed_I=pi,fixed_C=pc,expected_I=round(est(2),7),expected_C=round(est(1),7))
def main():
    pool,A=prepare(P)
    buf=io.StringIO(newline='')
    with (P/'trials.jsonl').open() as f:
        for j,line in enumerate(f):
            d=measure(json.loads(line),pool,A)
            if j==0:
                writer=csv.DictWriter(buf,fieldnames=list(d));writer.writeheader()
            writer.writerow(d)
    file=P/'matched.csv'
    if '--check' in sys.argv:
        require(file.read_bytes().replace(b'\r\n',b'\n')==buf.getvalue().encode('utf-8-sig').replace(b'\r\n',b'\n'),'matched values')
    else:file.write_bytes(buf.getvalue().encode('utf-8-sig'))
    print('PASS',j+1,'fixed-load comparisons and expected scores')
if __name__=='__main__':main()
