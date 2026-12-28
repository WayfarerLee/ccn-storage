"""A nested robust route. Only rows meeting an independent clique lower bound
are optimal for the count of distinct possible incompatibilities within parents.
There is no claim about globally minimum caution or cumulative moves.
"""
from results import *
def squeeze(d,cl,seed):
    rng=random.Random(seed)
    n=len(d);q=len(cl)
    x=np.full(n,-1,int);x[cl]=np.arange(q)
    dis=(d==2)
    conflict=dis[:,cl].copy()
    size=np.ones(q)
    deg=dis.sum(1)
    order=rng.sample(list(range(q)),q)
    noise=np.array([rng.random() for i in range(n)])
    for _ in range(n-q):
        rank=conflict.sum(1)*1500+deg+noise*250
        rank[x>=0]=-1
        i=rank.argmax()
        legal=[j for j in order if not conflict[i,j]]
        if not legal:return None
        j=max(legal,key=lambda j:size[j] if seed%2 else min(size[j],2))
        x[i]=j;size[j]+=1;conflict[:,j]|=dis[:,i]
    return x+1

def refine(h,x,locked,pairs):
    """Strictly lower the count of inside-cell cautions, keeping all tight merges."""
    q=max(x)
    mate={k:i for a,b in pairs for k,i in ((a,b),(b,a))}
    rows=np.eye(q,dtype=np.int32)[x-1]
    counts=(h==2).astype(np.int32)@rows
    caut=(h==1).astype(np.int32)@rows
    other=np.array([mate.get(j,j)-1 for j in range(1,q+1)])
    while True:
        changed=0
        for i in range(len(x)):
            if locked[i]:continue
            a=x[i]-1
            vals=np.where((counts[i]==0)&(counts[i,other]==0),caut[i],len(x))
            b=vals.argmin()
            if vals[b]>=caut[i,a]:continue
            x[i]=b+1
            for mat,s in ((counts,2),(caut,1)):
                col=(h[:,i]==s).astype(np.int32)
                mat[:,a]-=col
                mat[:,b]+=col
            changed+=1
        if not changed:break
    return x

def quotient(d,x):
    a=np.eye(max(x),dtype=np.int64)[x-1]
    return [(a.T@(d==v).astype(np.int64)@a) for v in [2,1]]

def choose(h,cl,q,basic):
    pairs=fixed_merges(h,basic,q)
    if len(pairs)<q-48:
        for s in range(50):
            trial=squeeze(h,cl,s)
            if trial is None:continue
            edges=fixed_merges(h,trial,q)
            if len(edges)>len(pairs):basic,pairs=trial,edges
            if len(pairs)>=q-48:break
    check(len(pairs)>=q-48,'no direct tight path')
    x=refine(h,basic.copy(),np.isin(np.arange(len(h)),cl),pairs)
    parts={j:[j] for j in range(1,q+1)}
    sizes=np.bincount(x)
    I,C=quotient(h,x)
    def rank(pair):
        a,b=pair
        return I[a-1,b-1],C[a-1,b-1],min(sizes[a],sizes[b]),a,b
    merges=[]
    while len(parts)>1:
        a,b=min(pairs if pairs else itertools.combinations(parts,2),key=rank)
        if pairs:pairs.remove((a,b))
        if sizes[b]>sizes[a]:a,b=b,a
        merges.append((b,a))
        sizes[a]+=sizes[b]
        parts[a]+=parts.pop(b)
        for v in I,C:
            v[a-1]+=v[b-1]
            v[:,a-1]+=v[:,b-1]
    return x,merges

def evaluate(generate=False):
    m=Model()
    proof=read(HERE/'proof.csv')
    saved=read(HERE/'route_cells.csv') if not generate else None
    sequence=read(HERE/'merges.csv') if not generate else None
    results=[];moves=[];cells=[]
    for name,d in envelopes(m):
        v=np.array([int(r[name]) for r in proof]);cl=list(np.flatnonzero(v<0));q=len(cl)
        h=alkali(m,name,d)
        if generate:x,merges=choose(h,cl,q,abs(v))
        else:
            rows=[r for r in saved if r['scope']==name]
            check([r['id'] for r in rows]==m.ids,'id ordering')
            x=np.array([int(r['cell']) for r in rows])
            merges=[(int(r['removed']),int(r['retained'])) for r in sequence if r['scope']==name]
        cells.extend([[name,i,u] for i,u in zip(m.ids,x)])
        check(len(merges)==q-1 and valid(h,cl,x)==q,'cell certificate')
        u,w=tally(d,x);ua,wa=tally(h,x)
        y=x.copy();total=0;low=q
        for k in range(q,0,-1):
            if k<q:
                a,b=merges[q-k-1]
                check(a in y and b in y and a!=b,'merge validity')
                shift=int((y==a).sum())
                check(shift<=(y==b).sum(),'smaller parent moves')
                total+=shift
                moves.append([name,k+1,k,a,b,shift])
                y[y==a]=b
            else:shift=0
            check(len(set(y))==k and len(set(zip(x,y)))==q,'nested labels')
            I,C=tally(d,y);ia,ca=tally(h,y)
            r,z=divmod(q,k)
            bound=k*r*(r-1)//2+z*r
            check(bound<=I<=ia and (k<48 or ia==bound),'primary lower bound')
            if ia==bound:low=k
            results.append([name,k,q,bound,I,C,ia,ca,u,w,ua,wa,shift,total,int(I==bound),int(ia==bound)])
        print('PASS',name,'lowest tight K',low,'cell C',w,'all moves',total)
    save('route_cells.csv',['scope','id','cell'],cells,generate)
    save('merges.csv',['scope','from_k','to_k','removed','retained','moved'],moves,generate)
    save('sequence.csv','scope k cells clique_lower union_I envelope_C stress_I stress_C cell_I cell_C stress_cell_I stress_cell_C moved cumulative exact_I exact_stress_I'.split(),results,generate)

if __name__=='__main__':evaluate('--search' in sys.argv)
