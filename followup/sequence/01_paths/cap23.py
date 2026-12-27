"""Optional uniform cap on the number of child cells in any parent. Column generation."""
from paths import *
from scipy.optimize import linprog,milp,LinearConstraint,Bounds
drop=order[:25];keep=order[25:]
def groups(key,h,q):
    opt=sorted(((int(key[x]-D[x,h]*scale),x) for x in drop if key[x]>D[x,h]*scale),reverse=True)
    best=(0,())
    def price(a,v,opts):
        nonlocal best
        best=max(best,(v,a))
        if len(a)==q-1:return
        for i,(val,t)in enumerate(opts):
            if v+sum(y for y,x in opts[i:i+q-1-len(a)])<=best[0]:return
            sub=sorted(((y-scale*int(D[x,t]),x)for y,x in opts[i+1:]if y>scale*int(D[x,t])),reverse=True)
            price(a+(t,),v+val,sub)
    price((),0,opt)
    return best
scale=100000
def calc(q):
    cols={}
    def add(h,a):
        a=tuple(sorted(a));cols[h,a]=int(sum(D[x,y]for x,y in itertools.combinations([h]+list(a),2)))
    for i,h in enumerate(keep):
        add(h,());add(h,drop[i::23])
        for x in drop:add(h,(x,))
    for itr in range(101):
        A=np.zeros((48,len(cols)))
        for j,(h,a)in enumerate(cols):
            A[order.index(h),j]=1
            for x in a:A[order.index(x),j]=1
        cost=np.array(list(cols.values()))
        sol=linprog(cost,A_eq=A,b_eq=np.ones(48),method='highs')
        need(sol.success,'LP')
        key={x:round(float(y)*scale)for x,y in zip(order,sol.eqlin.marginals)}
        prices={};added=0
        for h in keep:
            v,a=groups(key,h,q);prices[h]=v
            if v+key[h]>2:
                n=len(cols);add(h,a);added+=len(cols)-n
        if added==0:break
    need(itr<100,'loop')
    low=(sum(key[x]for x in drop)-sum(prices.values())+scale-1)//scale
    # Supply all tight nonnegative marginal subsets for an integral witness.
    for h in keep:
        def grow(hist,score,options):
            slack=q-1-len(hist)
            if score==prices[h]:add(h,hist)
            if slack==0:return
            for i,(v,x) in enumerate(options):
                left=options[i:i+slack]
                ub=sum(max(0,val-scale*j) for j,(val,_)in enumerate(left))
                if score+ub<prices[h]:return
                more=sorted(((t-scale*int(D[x,y]),y)for t,y in options[i+1:] if t>=scale*int(D[x,y])),reverse=True)
                grow(hist+(x,),score+v,more)
        grow((),0,sorted(((key[x]-scale*int(D[x,h]),x) for x in drop if key[x]>=scale*int(D[x,h])),reverse=True))
    twins=defaultdict(list)
    for x in drop:
        twins[key[x],tuple(1 if y==x else int(D[x,y]) for y in order)].append(x)
    types=list(twins.values())
    cat={x:t for t,a in enumerate(types) for x in a}
    modes=sorted({(h,tuple(sorted(cat[x] for x in a)))for (h,a),v in cols.items()
                  if sum(key[x]for x in a)-scale*v==prices[h]})
    A=np.zeros((len(types)+23,len(modes)))
    for j,(h,aa)in enumerate(modes):
        for t in aa:A[t,j]+=1
        A[len(types)+keep.index(h),j]=1
    limits=[len(a)for a in types]+[1]*23
    z=milp(np.zeros(len(modes)),integrality=np.ones(len(modes)),constraints=LinearConstraint(A,limits,limits),bounds=Bounds(0,1))
    need(z.success,'tight cover')
    p={}
    for j,(h,aa)in enumerate(modes):
        if z.x[j]>.5:
            for t in aa:p[types[t].pop()]=h
    upp=icost(pack(p));need(set(p)==set(drop)and max(Counter(p.values()).values())<q and low==upp,'solution')
    print('cap',q,'cycles',itr,'LP',sol.fun,'lower',low,'witness',upp,flush=True)
    return dict(cap=q,lower=low,attained=upp,scale=scale,prices={x:key[x]for x in drop},discount=prices,plan=p)
if __name__=='__main__':
    proofs=[calc(q) for q in range(3,10)]
    (HERE/'cap23.json').write_text(json.dumps(proofs,indent=2)+'\n',encoding='utf8')
    rows=[]
    for s in proofs:
        tag='cap'+str(s['cap'])
        rows+=write_path(tag,schedule(s['plan'],23))
    write('cap23_paths.csv',rows)
