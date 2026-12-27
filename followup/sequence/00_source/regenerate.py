"""Read the fixed public ZIP only. Outputs are model checks, not site layouts."""
import csv, hashlib, io, itertools, json, sys, zipfile
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.optimize import linear_sum_assignment

out=Path(__file__).resolve().parent
sha='3c6763fdda568a391aeff0b4734d389576505b3e'
prefix='ccn-storage-'+sha
src=Path(sys.argv[1]) if len(sys.argv)>1 else out/(prefix+'.zip')
def require(cond,why):
    if not cond: raise ValueError(why)
require(hashlib.sha256(src.read_bytes()).hexdigest()=='ad1c73301baa8277dc7026714b2ca6909881a0c79134a79be06fe1d51fb537ee','wrong ZIP')
z=zipfile.ZipFile(src)
def read(name):
    return list(csv.DictReader(io.StringIO(z.read(prefix+'/'+name).decode('utf-8-sig'))))
def write(name,data):
    with (out/name).open('w',encoding='utf-8-sig',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
tables={v['table']:v['rows'] for v in json.loads(z.read(prefix+'/expected/tables.json'))}
mat=read('data/materials.csv')
ids=[v['id']for v in mat]
n=len(ids)
require(len(set(ids))==n==767,'records')
def ordered(file):
    rows=read('certificates/allocations/'+file+'.csv')
    byid={v['id']:v for v in rows}
    require(len(rows)==n and set(byid)==set(ids),file)
    return [byid[key]for key in ids]
base=ordered('minimum')
extra=ordered('one_cell')
grp=[tuple(map(int,v['groups'].split(';')))for v in mat]
rules={}
for row in read('data/group_pairs.csv'):
    a,b=int(row['group_a']),int(row['group_b'])
    rules[a,b]=rules[b,a]=['Compatible','Caution','Incompatible'].index(row['compatibility'])
M=np.zeros((n,n),dtype=np.int8)
for i in range(n):
    for j in range(i):
        M[i,j]=M[j,i]=max(rules[x,y]for x in grp[i]for y in grp[j])
require(np.bincount(M[np.triu_indices(n,1)]).tolist()==[123930,69169,100662],'pair count')
E=M==2
neigh=[set(np.flatnonzero(row).tolist()) for row in E]
def assess(v):
    vals=[];ni=nc=0
    for label in set(v):
        pos=np.flatnonzero(v==label);m=len(pos)
        if m<2: continue
        q=M[np.ix_(pos,pos)]
        i=int((q==2).sum())//2;c=int((q==1).sum())//2
        vals.append(Fraction(100*(2*i+c),m*(m-1)))
        ni+=i;nc+=c
    return ni,nc,sum(vals)/len(vals),max(vals)
def odd_cycle(vertices):
    # BFS. A same-parity edge closes an odd cycle through the branch point.
    paths={}
    for root in sorted(vertices):
        if root in paths: continue
        paths[root]=[root]
        queue=[root]
        for u in queue:
            for v in sorted(neigh[u]&vertices):
                if v not in paths:
                    paths[v]=paths[u]+[v];queue.append(v)
                elif len(paths[u])%2==len(paths[v])%2:
                    p,q=paths[u],paths[v]
                    j=0
                    while j<min(len(p),len(q)) and p[j]==q[j]:j+=1
                    cycle=p[j-1:]+list(reversed(q[j:]))
                    require(len(cycle)>=3 and len(cycle)%2 and len(set(cycle))==len(cycle) and
                            all(y in neigh[x] for x,y in zip(cycle,cycle[1:]+cycle[:1])),'odd cycle')
                    return cycle
    raise ValueError('No odd cycle')

def refine(vertices):
    # Drop a vertex only if a non-neighbour has a containing neighbourhood.
    # Copy that vertex's colour back after colouring the induced subgraph.
    adj={v:neigh[v]&vertices for v in vertices}
    order=[]
    while True:
        found=False
        seq=sorted(adj,key=lambda x:(len(adj[x]),x))
        for x in seq:
            y=next((v for v in reversed(seq)if v!=x and adj[x]<=adj[v]),None)
            if y is not None:
                order.append((x,y))
                for u in adj.pop(x):adj[u].remove(x)
                found=True;break
        if not found:break
    clique=[]
    for x in sorted(adj):
        c=[x];cand=adj[x].copy()
        while cand:
            v=max(cand,key=lambda u:(len(cand&adj[u]),len(adj[u]),-u))
            c.append(v);cand&=adj[v]
        if len(c)>len(clique):clique=c
    col={v:j for j,v in enumerate(clique)}
    def extend(left,limit):
        if not left:return True
        forbidden={u:{col[v]for v in adj[u]if v in col}for u in left}
        x=max(left,key=lambda v:(len(forbidden[v]),len(adj[v]),-v))
        for c in range(min(max(col.values())+2,limit)):
            if c in forbidden[x]:continue
            col[x]=c
            if extend(left-{x},limit):return True
            del col[x]
        return False
    limit=len(clique)
    while not extend(set(adj)-set(col),limit):
        limit+=1
    for x,y in reversed(order):col[x]=col[y]
    require(set(col)==vertices and len(set(col.values()))==limit,'coverage')
    require(all(col[x]!=col[y]for x in vertices for y in vertices&neigh[x]),'internal edge')
    return col,clique,limit

def num(s):return int(s.replace(',',''))
a1={int(r[0]):r for r in tables['나.1']}
a2={int(r[0]):r for r in tables['나.2']}
baseline={k:np.array([int(r['K'+str(k)]) for r in base])for k in range(1,50)}
Krows=[];links=[];witness=[dict(id=i)for i in ids];lower=[];splits=[]
for k in range(49,0,-1):
    v=baseline[k]
    require(len(set(v))==k, k)
    i,c,avg,mx=assess(v)
    require((i,c)==(num(a1[k][1]),num(a1[k][3])) and abs(float(avg)-float(a2[k][4]))<=.00501 and abs(float(mx)-float(a2[k][5]))<=.00501,k)
    final=np.zeros(n,dtype=int)
    cells=0
    for g in sorted(set(v)):
        members=set(np.flatnonzero(v==g).tolist())
        col,clique,size=refine(members)
        cycle=odd_cycle(members) if len(clique)<size else []
        require((len(clique)==size or (cycle and size==3)) and all(y in neigh[x] for x,y in itertools.combinations(clique,2)),'lower bound')
        lower.append(dict(K=k,parent=int(g),members=len(members),cells=size,clique_size=len(clique),clique_ids=';'.join(ids[u]for u in clique),odd_cycle_ids=';'.join(ids[u]for u in cycle)))
        for u,label in col.items():final[u]=cells+label+1
        cells+=size
    require(len(set(final))==len(set(zip(v,final)))==cells==num(a2[k][3]) and cells-k==num(a2[k][2]),str(k)+' compartments')
    require(not E[final[:,None]==final].any(), k)
    for u in range(n):witness[u]['K'+str(k)]=int(final[u])
    q=E&(v[:,None]==v)
    Krows.append(dict(K=k,initial_I=i,initial_C=c,records_in_I=int(q.any(1).sum()),avg_CHI=round(float(avg),4),max_CHI=round(float(mx),4),grouped_extra=cells-k,final_cells=cells,final_I=0))
    if k>=2:
        v2=baseline[k-1]
        table=np.zeros((k,k-1),dtype=int)
        np.add.at(table,(np.unique(v,return_inverse=True)[1],np.unique(v2,return_inverse=True)[1]),1)
        a,b=linear_sum_assignment(-table)
        moved=n-int(table[a,b].sum())
        split=int(np.sum(np.sum(table>0,axis=1)>1))
        prev={(int(i),int(j))for i,j in zip(*np.nonzero(np.triu(q)))}
        new={(int(i),int(j))for i,j in zip(*np.nonzero(np.triu(E&(v2[:,None]==v2))))}
        require((not split)==(len(new&prev)==len(prev) and np.count_nonzero(table)==k),'nesting')
        # Every direct reduction from K nonempty groups to K-1 without
        # splitting is one unordered pair of parent groups. Charge all cross edges.
        group_ids=np.unique(v)
        bins=np.searchsorted(group_ids,v)
        weights=np.zeros((k,k),dtype=int)
        ix,iy=np.where(E)
        np.add.at(weights,(bins[ix],bins[iy]),1)
        require(int(weights.trace())==2*i and np.array_equal(weights,weights.T),'edge weights')
        cost,h1,h2=min((int(weights[u,w]),int(group_ids[u]),int(group_ids[w]))for u,w in itertools.combinations(range(k),2))
        gap=i+cost-len(new)
        require(gap>=0 and (split or gap==0),'direct merge')
        links.append(dict(start_K=k,end_K=k-1,merge_only=int(split==0),best_merge_cost=i+cost,best_merge_gap=gap,best_merge_parent_a=h1,best_merge_parent_b=h2,old_groups_split=split,relabeled_records_changed=moved,I_before=len(prev),I_after=len(new),I_added=len(new-prev),I_removed=len(prev-new),I_retained=len(prev&new)))
    if 2<=k<=47:
        moved=np.array([int(row['K'+str(k)])==1 for row in extra])
        require(len(set(v[moved]))==1 and not E[np.ix_(moved,moved)].any(),k)
        v2=v.copy();v2[moved]=int(v.max())+1
        require(len(set(v2))==k+1,k)
        i2,c2,av2,mx2=assess(v2)
        fixed=[]
        for label in set(v):
            pos=np.flatnonzero(v==label);m=len(pos)
            if m<2:continue
            zt=M[np.ix_(pos,pos)]
            same=v2[pos,None]==v2[pos]
            pts=2*int(((zt==2)&same).sum())+int(((zt==1)&same).sum())
            fixed.append(Fraction(50*pts,m*(m-1)))
        fmean=sum(fixed)/len(fixed)
        require(fmean<avg and i2<i,'fixed denominator')
        splits.append(dict(K=k,fixed_denominator_after=round(float(fmean),5),I_before=i,I_after=i2,mean_before=round(float(avg),5),mean_after=round(float(av2),5),mean_up=int(av2>avg),max_before=round(float(mx),5),max_after=round(float(mx2),5),max_up=int(mx2>mx)))
    print('checked',k,cells,flush=True)
write('K49.csv',Krows);write('transitions.csv',links);write('one_cell.csv',splits)
write('refinements.csv',witness);write('parent_proofs.csv',lower)
results=dict(source=sha,records=n,baseline_layouts=len(Krows),total_parents=len(lower),clique_tight=sum(v['clique_size']==v['cells'] for v in lower),merge_only_start_k=[r['start_K']for r in links if r['merge_only']],optimal_by_merging=sum(r['best_merge_gap']==0 for r in links),merging_strictly_worse=sum(r['best_merge_gap']>0 for r in links),mergers_tested=sum(k*(k-1)//2 for k in range(2,50)),changed_pairs_transitions=sum(r['I_removed']>0 for r in links),new_total=sum(r['I_added']for r in links),removed_total=sum(r['I_removed']for r in links),one_cell_tests=len(splits),I_decreased=sum(r['I_after']<r['I_before'] for r in splits),mean_increased=sum(r['mean_up']for r in splits),max_increased=sum(r['max_up']for r in splits),final_cells_distribution=Counter(v['final_cells']for v in Krows))
alt=np.array([int(row['mean_K3'])for row in ordered('other')])
i,c,avg,mx=assess(alt)
require(len(set(alt))==3 and (i,c)==(76674,65580),'three groups')
results.update(fixed_mean_decreased=len(splits),comparison_K3=dict(I=i,C=c,mean=float(avg),maximum=float(mx)))
print(results)
(out/'review.json').write_text(json.dumps(results,indent=2)+'\n',encoding='utf8')

