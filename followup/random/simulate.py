"""Fixed local repeated inventory experiment. Python 3.13 + numpy. Run only on scratch copies to regenerate."""
from pathlib import Path
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import hashlib,json,random,csv,sys,os,io
import numpy as np
P=Path(__file__).resolve().parent
D=json.loads((P/'design.json').read_text('utf-8-sig'))
def rows(f):return list(csv.DictReader(io.StringIO((P/f).read_text('utf-8-sig'))))
def test(v,msg):
    if not v:raise ValueError(msg)
def init():
    global POP,Z
    a=rows('population.csv')
    POP={s:np.repeat(np.arange(len(a)),[int(v[s])for v in a])for s in set(t[0]for t in D['arms'])}
    groups=[list(map(int,t['rg_ids'].split(';')))for t in a]
    rating=np.full((128,128),-1,np.int8)
    for r in rows('rules.csv'):
        i,j=int(r['rg_a']),int(r['rg_b']);rating[i,j]=rating[j,i]=['Compatible','Caution','Incompatible'].index(r['grade'])
    b=np.stack([rating[t].max(axis=0)for t in groups])
    Z=np.stack([b[:,t].max(axis=1)for t in groups])
    test((Z==Z.T).all() and Z.min()>=0,'rules')
def indices(x):
    while x:
        a=x&-x;yield a.bit_length()-1;x-=a
def masks(A):
    return [int.from_bytes(t,'little')for t in np.packbits(A,axis=1,bitorder='little')]
def first_fit(adj):
    use=[];base=[]
    for x,bits in enumerate(adj):
        for g,t in enumerate(use):
            if not(t&bits):
                use[g]|=1<<x;base.append(g);break
        else:base.append(len(use));use.append(1<<x)
    return base
def color(E,adj):
    # Nesting of neighborhoods permits copying a non-neighbor's color.
    n=len(adj);ret=[];follow=list(range(n))
    for v in sorted(range(n),key=lambda x:-adj[x].bit_count()):
        m=adj[v]
        for w in ret:
            if m&adj[w]==m:follow[v]=w;break
        else:ret.append(v)
    A=masks(E[np.ix_(ret,ret)]);b=len(A);allbits=(1<<b)-1
    degree=[a.bit_count()for a in A]
    def lower(mode):
        left=allbits;cl=[]
        while left:
            v=max(indices(left),key=lambda i:((A[i]&left).bit_count(), mode*degree[i], -i))
            cl.append(v);left&=A[v]
        return cl
    cl=max([lower(1),lower(-1)],key=len)
    def upper(start,tie):
        used=[0]*b;c=[-1]*b;left=allbits
        def put(x,bit):
            nonlocal left
            c[x]=bit.bit_length()-1;left^=1<<x
            for y in indices(left&A[x]):used[y]|=bit
        for j,v in enumerate(start):put(v,1<<j)
        while left:
            v=max(indices(left),key=lambda i:(used[i].bit_count(),degree[i] if tie==0 else (A[i]&left).bit_count(),-i))
            put(v,(used[v]+1)&~used[v])
        return c
    c=upper(cl,0)
    if max(c)+1>len(cl):
        c=min([c,upper(cl,1),upper([],1),upper([],0)],key=max)
    if max(c)+1>len(cl):
        # A limited search for a clique with one vertex from each color.
        bits=[0]*(max(c)+1)
        for i,j in enumerate(c):bits[j]|=1<<i
        count=0
        def trans(L):
            nonlocal count
            count+=1
            if not L:return []
            u=min(L,key=int.bit_count);rest=[t for t in L if t!=u]
            for v in indices(u):
                if count>2000:break
                sub=trans([a&A[v]for a in rest])
                if sub is not None:return [v]+sub
        ans=trans(bits)
        if ans is not None:cl=ans
    out=dict(zip(ret,c))
    return [out[x]for x in follow],[ret[x]for x in cl]
def table(B,lab,u):
    x,y=np.nonzero(np.triu(B,1))
    idx=np.asarray(lab,dtype=np.int32)
    T=np.bincount(idx[x]*u+idx[y],minlength=u*u).reshape(u,u)
    return T+T.T
def cost(T,p):
    d=np.array(p)
    return int(T[d[:,None]==d].sum())//2
def design(sz,A,F):
    u=len(sz);k=(u+1)//2
    order=sorted(range(u),key=lambda j:(sz[j],j))
    drop=order[:u-k];keep=order[u-k:]
    def one(mode,cap):
        to=list(range(u));num=[1]*u;load=list(sz);B=A.copy();C=F.copy()
        for x in drop:
            if mode=='hub':h=keep[-1]
            elif mode=='light':h=min(keep,key=lambda j:(load[j],j))
            else:h=min((j for j in keep if num[j]<cap),key=lambda j:(B[x,j],C[x,j],load[j],j))
            to[x]=h;num[h]+=1;load[h]+=sz[x];B[:,h]+=A[:,x];C[:,h]+=F[:,x]
        return to
    data={'K':k,'M':sum(sz[x]for x in drop)}
    for name,cap in [('light',u),('hub',u),('plan',u),('cap4',4)]:
        v=one(name,cap)
        data[name]=v;data[name+'_I']=cost(A,v);data[name+'_C']=cost(F,v)
        data[name+'_peak']=max(Counter(v).values())
    return data
def run(args):
    scope,n,rep=args
    pop=POP[scope];seed='ccn-local-v1|'+scope+'|'+str(n)+'|'+str(rep)
    sample=random.Random(seed).sample(range(len(pop)),n)
    idx=pop[sample];W=Z[np.ix_(idx,idx)]
    np.fill_diagonal(W,0)
    E=W==2;C=W==1;adj=masks(E)
    base=first_fit(adj);colors,clique=color(E,adj)
    g=max(base)+1;u=max(colors)+1;l=len(clique)
    test(int(E[np.ix_(clique,clique)].sum())==l*(l-1),'clique')
    for lab in [base,colors]:
        known=[0]*len(lab)
        for j,h in enumerate(lab):
            test(not(known[h]&adj[j]),'internal');known[h]|=1<<j
    T=table(E,colors,u);F=table(C,colors,u)
    sz=np.bincount(colors).tolist();b=np.array(base)
    r=dict(scope=scope,n=n,rep=rep,I=int(E.sum())//2,C=int(C.sum())//2,U=u,L=l,K=None,G=g,
           post_C=int(F.trace())//2,base_C=int(C[b[:,None]==b].sum())//2,profiles=len(set(idx.tolist())))
    r.update(design(sz,T,F))
    r.update(sample=sample,clique=clique,colors=colors,base=base)
    return r
def allargs():return [(s,n,j)for s,n,m in D['arms']for j in range(1,m+1)]
def main():
    pathlib=P/'trials.jsonl'
    test(not pathlib.exists(),'use clean scratch copy')
    print('design',hashlib.sha256((P/'design.json').read_bytes()).hexdigest(),'trials',len(allargs()),flush=True)
    with ProcessPoolExecutor(max_workers=int(sys.argv[1])if len(sys.argv)>1 else 6,initializer=init) as pool, pathlib.open('w',encoding='utf8',newline='\n')as f,(P/'metrics.csv').open('w',encoding='utf-8-sig',newline='')as g:
        for i,v in enumerate(pool.map(run,allargs(),chunksize=8),1):
            if i==1:
                keys=[k for k in v if not isinstance(v[k],list)]
                out=csv.DictWriter(g,keys,extrasaction='ignore');out.writeheader()
            f.write(json.dumps(v,separators=(',',':'))+'\n');out.writerow(v)
            if i%250==0:print(i,v['scope'],v['n'],v['rep'],flush=True);f.flush();g.flush()
    print('PASS all committed samples and witness generation')
if __name__=='__main__':main()
