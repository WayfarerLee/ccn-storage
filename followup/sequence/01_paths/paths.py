"""Actual sequential paths and pointwise benchmarks; no external solver."""
from model import *
# K49 starts with the public zero-conflict grouping in every arm.
anchor_start={49:(base49,base49),48:(W,W)}
order=sorted(anchors,key=lambda i:(S[i],i))
order.remove(H);order.append(H)
bounds={k:2+sum(S[g]for g in order[:48-k])for k in range(1,49)}
def pack(p):
    r=np.arange(50)
    for a,b in p.items():r[a]=b
    return r[W]
def merged(mode):
    alive=set(anchors);size=S.copy();q=W.copy();w=D.copy();path=dict(anchor_start)
    for k in range(47,0,-1):
        if mode=='hub':
            a=order[47-k];b=H
        else:
            def key(ab):
                i,j=ab
                if mode=='small':return size[i],w[i,j],size[j],i,j
                if mode=='edge':return w[i,j],size[i],size[j],i,j
                raise ValueError(mode)
            a,b=min(itertools.permutations(sorted(alive),2),key=key)
        q=np.where(q==a,b,q);alive.remove(a);size[b]+=size[a]
        for j in alive-{b}:
            w[b,j]+=w[a,j];w[j,b]=w[b,j]
        path[k]=(q,W)
    return path
def keep48():
    p={k:ref[k]for k in range(27,50)}
    for lo,hi in [(12,15),(16,21)]:
        rows=read('followup/isolation/witnesses_%d_%d.csv'%(lo,hi))
        for k in range(lo,hi+1):
            p[k]=col(rows,'group'+str(k),'target_id'),col(rows,'color'+str(k),'target_id')
    rows=read('certificates/allocations/other.csv')
    for k in range(22,27):
        p[k]=col(rows,'final48_K'+str(k)),col(rows,'final48_K'+str(k)+'_cell')
    return p

def terminal(k,seed):
    # Only close the lightest 48-k cells of W. Route each once to a permanent parent.
    # Greedy multi-start with strict one-cell descent. Scores are feasible, not global lower bounds for I.
    drop=order[:48-k];keep=order[48-k:]
    rng=np.random.default_rng(seed)
    perm=sorted(drop,key=lambda x:(-int(D[x].sum()),x)) if seed==0 else list(rng.permutation(drop))
    p={g:g for g in keep}
    cost=D.copy()
    for a in perm:
        b=min(keep,key=lambda b:(cost[a,b],b))
        p[int(a)]=b;cost[:,b]+=D[:,a]
    while True:
        improved=False
        for a in perm:
            last=p[a]
            b=min(keep,key=lambda b:(cost[a,b],b))
            if cost[a,b]<cost[a,last]:
                cost[:,last]-=D[:,a];cost[:,b]+=D[:,a];p[int(a)]=b;improved=True
        if not improved:break
    return sum(int(cost[x,p[x]])for x in anchors)//2,p
def schedule(p,k):
    # The chronological closing order is fixed. Transfers go to their final parent directly.
    z=dict(anchor_start);q=W.copy()
    for t,a in enumerate(order[:48-k],1):
        q=np.where(q==a,p[a],q);z[48-t]=q,W
    return z
def write_path(mode,path):
    rows=[];labels=[]
    total=internal=0
    for k in sorted(path,reverse=True):
        p,c=path[k]
        check(k,p,c)
        if mode!='free' and k<49:need(len(set(c))==48,(mode,k))
        if k==49:a=b=0
        elif mode in ['free','cert48'] or k==48:a,b=continued(path[k+1],path[k])
        else:
            prev=path[k+1][0];a=int(sum(p!=prev));b=0
            need(a==N-matched(prev,p)[0],(mode,k,'nonminimal overlap'))
        total+=a;internal+=b
        if mode=='hub' or mode.startswith('stop'):need(total==bounds.get(k,0),(mode,k,'LB'))
        rows.append(dict(path=mode,K=k,step_parent=a,step_inner=b,step_total=a+b,cum_parent=total,cum_inner=internal,cum_total=total+internal,initial_I=icost(p),initial_C=ccost(p),extra=len(set(c))-k,final_cells=len(set(c)),final_I=icost(c),final_C=ccost(c),largest_parent=max(Counter(p).values()),largest_cells_in_parent=max(len(set(c[p==x]))for x in set(p))))
    return rows

if __name__=='__main__':
    paths={'free':ref,'cert48':keep48(),'hub':merged('hub'),'small':merged('small'),'edge':merged('edge')}
    stop=[];plans=[]
    for k in range(48,0,-1):
        score,j,p=min((sc,j,plan)for j in range(32)for sc,plan in [terminal(k,j)])
        state=pack(p);check(k,state,W)
        need(icost(state)==score,'terminal score')
        stop.append(dict(K=k,cumulative_moves=bounds[k],initial_I=score,initial_C=ccost(state),extra=48-k,final_cells=48,final_I=0,final_C=ccost(W),seed=j))
        for rank,x in enumerate(order):plans.append(dict(K=k,cell=x,parent=p[x],closed_at_K=47-rank if x!=p[x]else ''))
        if k in [40,32,27,26,24,23,20,16,15,12,10,7,5,3,2]:
            paths['stop'+str(k)]=schedule(p,k)
    write('destinations.csv',stop);write('dest_plan.csv',plans)
    out=[];data=[dict(id=x)for x in IDS]
    for mode,path in paths.items():
        results=write_path(mode,path);out.extend(results)
        print(mode,'through',results[-1]['K'],'parent+inner',results[-1]['cum_parent'],results[-1]['cum_inner'],'I',results[-1]['initial_I'],flush=True)
        if mode.startswith('stop'):continue
        for k in sorted(path,reverse=True):
            p,c=path[k]
            for t,row in enumerate(data):
                row[f'{mode}_G{k}']=p[t];row[f'{mode}_C{k}']=c[t]
    write('paths.csv',out);write('assignments.csv',data)
    Z.close()

