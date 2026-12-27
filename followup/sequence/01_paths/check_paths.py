"""Independent path replay from public CSVs. Python 3.13 + NumPy.
Run from any working directory: python -B check_paths.py
No code from the planners or frozen archive is imported. Costs count records,
not containers, time, distance, or simultaneous physical operations.
"""
import csv,hashlib,io,itertools,json,zipfile
from collections import Counter,defaultdict
from functools import lru_cache
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
SRC=HERE.parent/'00_source'
PREFIX='ccn-storage-3c6763fdda568a391aeff0b4734d389576505b3e'

def test(ok,reason):
    if not ok:raise ValueError(reason)
def readfile(path):
    with path.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def readzip(name):
    return list(csv.DictReader(io.StringIO(bundle.read(PREFIX+'/'+name).decode('utf-8-sig'))))
def keyed(rows,key):
    t={r[key]:r for r in rows}
    test(len(t)==len(rows) and set(t)==set(ids),key)
    return [t[x]for x in ids]
def col(rows,key):return tuple(int(r[key])for r in rows)
def sha(file):return hashlib.sha256(file.read_bytes().replace(b'\r\n',b'\n')).hexdigest()
test(sha(SRC/(PREFIX+'.zip'))=='ad1c73301baa8277dc7026714b2ca6909881a0c79134a79be06fe1d51fb537ee','ZIP fingerprint')
test(sha(SRC/'refinements.csv')=='27723b25f64cb024cb8f134858a8c0acaa4278b3a951474d793a5dda994e7a7e','free cell fingerprint')
bundle=zipfile.ZipFile(SRC/(PREFIX+'.zip'))
records=readzip('data/materials.csv')
ids=[r['id']for r in records];n=len(ids)
test(n==len(set(ids))==767,'record count')
rules={frozenset((r['group_a'],r['group_b'])):r['compatibility'] for r in readzip('data/group_pairs.csv')}
groups=[set(r['groups'].split(';')) for r in records]
iedges=[];cedges=[]
for i,j in itertools.combinations(range(n),2):
    types={rules[frozenset((x,y))]for x in groups[i]for y in groups[j]}
    if 'Incompatible'in types:iedges.append((i,j))
    elif 'Caution'in types:cedges.append((i,j))
test((len(iedges),len(cedges))==(100662,69169),'pair rules')
ii,jj=np.array(iedges,dtype=int).T
ic,jc=np.array(cedges,dtype=int).T
@lru_cache(maxsize=2400)
def internal(xs):
    a=np.asarray(xs)
    return int(np.count_nonzero(a[ii]==a[jj])),int(np.count_nonzero(a[ic]==a[jc]))
print('PASS public ratings: 767 records, 100662 I and 69169 C pairs')

# Square padding supports different parent or cell counts. Integer primal-dual
# certificates prove each assignment optimum including all overlap tie-breaks.
assignments_checked=0
def maximum(scores):
    global assignments_checked
    assignments_checked+=1
    size=max(len(scores),len(scores[0]))
    if size==1:return scores[0][0]
    table=[[0]+[-c for c in row]+[0]*(size-len(row))for row in scores]
    table=[[0]*(size+1)]+table+[[0]*(size+1) for _ in range(size-len(scores))]
    U=[0]*(size+1);V=U.copy();owner=U.copy()
    for left in range(1,size+1):
        owner[0]=left
        slack=[10**12]*(size+1);back=[0]*(size+1);todo=set(range(1,size+1));col0=0
        while owner[col0]:
            row=owner[col0]
            for j in todo:
                red=table[row][j]-U[row]-V[j]
                if red<slack[j]:slack[j]=red;back[j]=col0
            candidate=min(todo,key=slack.__getitem__)
            delta=slack[candidate]
            for j in range(size+1):
                if j in todo:slack[j]-=delta
                else:U[owner[j]]+=delta;V[j]-=delta
            todo.remove(candidate);col0=candidate
        while col0:
            owner[col0]=owner[back[col0]]
            col0=back[col0]
    val=sum(table[owner[j]][j]for j in range(1,size+1))
    test(len(set(owner[1:]))==size and val==sum(U[1:])+sum(V[1:]),'assignment primal-dual')
    test(all(U[i]+V[j]<=table[i][j]for i in range(1,size+1)for j in range(1,size+1)),'assignment dual feasibility')
    return -val
def matrix(counts):
    a=sorted({x for x,y in counts});b=sorted({y for x,y in counts})
    return [[counts.get((x,y),0)for y in b]for x in a]
def movement(old,new,full):
    # For each parent match, locally pair old and new cells. A record already
    # moving between parents cannot be charged again as an inner relocation.
    p,c=old;q,d=new
    joint=defaultdict(Counter)
    for x,y,u,v in zip(p,q,c,d):joint[x,y][u,v]+=1
    counts={pair:sum(cnt.values())for pair,cnt in joint.items()}
    h={pair:maximum(matrix(cnt))for pair,cnt in joint.items()}
    overlap=maximum(matrix(counts))
    if not full:
        # The saved parent names already attain maximum overlap; every retained
        # record also keeps its cell label under this feasible identification.
        same=sum(x==y for x,y in zip(p,q))
        test(overlap==same and all(x!=y or u==v for x,y,u,v in zip(p,q,c,d)),'persistent chain')
        return n-overlap,0,0,0
    T=n+1
    best=maximum(matrix({pair:T*counts[pair]+h[pair]for pair in joint}))
    a,b=divmod(best,T)
    least=T*overlap-maximum(matrix({pair:T*counts[pair]-h[pair]for pair in joint}))
    unrestricted=maximum(matrix(h))
    test(a==overlap and 0<=least<=b<=a<=n and unrestricted>=b,'two-level match')
    return n-a,a-b,b-least,unrestricted-b

ref=keyed(readzip('certificates/allocations/minimum.csv'),'id')
post=keyed(readfile(SRC/'refinements.csv'),'id')
known={k:(col(ref,f'K{k}'),col(post,f'K{k}'))for k in range(1,50)}
cert={k:known[k]for k in range(27,50)}
for a,b in [(12,15),(16,21)]:
    rows=keyed(readzip('followup/isolation/witnesses_%d_%d.csv'%(a,b)),'target_id')
    for k in range(a,b+1):cert[k]=col(rows,'group'+str(k)),col(rows,'color'+str(k))
other=keyed(readzip('certificates/allocations/other.csv'),'id')
for k in range(22,27):cert[k]=col(other,f'final48_K{k}'),col(other,f'final48_K{k}_cell')
bundle.close()
start=known[49][0]
fixed=tuple({'T0752':22,'T0749':14}.get(x,v)for x,v in zip(ids,start))
size=Counter(fixed)
test(len(size)==48 and sum(x!=y for x,y in zip(start,fixed))==2 and internal(fixed)[0]==0,'first closure')
hub=min(size,key=lambda x:(-size[x],x))
order=sorted((x for x in size if x!=hub),key=lambda v:(size[v],v))+[hub]
cross=Counter(tuple(sorted((fixed[i],fixed[j])))for i,j in iedges)
test(len(cross)==1128 and not any(x==y for x,y in cross),'48 fixed cells')
def cost(a,b):return cross[min(a,b),max(a,b)]
def repeat_search(k):
    # Recompute each candidate directly from the set of cells at a destination.
    # No incremental gain table or saved candidate scores are used.
    keep=order[48-k:];drop=order[:48-k]
    candidates=[]
    for seed in range(32):
        ranking=list(map(int,np.random.default_rng(seed).permutation(drop)))if seed else sorted(drop,key=lambda a:(-sum(cost(a,b)for b in size),a))
        contents={h:{h}for h in keep}
        destination={h:h for h in keep}
        def choose(a):
            return min((sum(cost(a,b)for b in contents[h]),h)for h in keep)
        for a in ranking:
            _,h=choose(a);destination[a]=h;contents[h].add(a)
        changed=True
        while changed:
            changed=False
            for a in ranking:
                old=destination[a];val,h=choose(a)
                if val<sum(cost(a,b)for b in contents[old]):
                    contents[old].remove(a);contents[h].add(a);destination[a]=h;changed=True
        val=sum(cost(a,b)for nodes in contents.values()for a,b in itertools.combinations(nodes,2))
        candidates.append((val,seed,destination))
    return min(candidates)

def metrics(k,state):
    g,c=state
    test(len(g)==len(c)==n and len(set(g))==k,'parent membership')
    owners={cell:parent for cell,parent in zip(c,g)}
    test(all(owners[child]==mother for child,mother in zip(c,g)),'a cell straddles parents')
    i,a=internal(g);j,b=internal(c)
    test(j==0,'final incompatible')
    return dict(initial_I=i,initial_C=a,extra=len(owners)-k,final_cells=len(owners),final_I=j,final_C=b,largest_parent=max(Counter(g).values()),largest_cells_in_parent=max(Counter(owners.values()).values()))
def compare(row,values,skip=()):
    test(set(row)==set(values)|set(skip),('schema',list(row)))
    for field,value in values.items():
        test(int(row[field])==value,(row.get('path','destinations'),row['K'],field,row[field],value))

data=keyed(readfile(HERE/'assignments.csv'),'id')
rows=readfile(HERE/'paths.csv');states={}
for row in rows:
    point=(row['path'],int(row['K']))
    test(point not in states,'duplicate path state')
    states[point]=row
used=set()
expected_fields={'id'}|{mode+'_'+tag+str(k)for mode in ['free','cert48','hub','small','edge']
                        for tag in 'GC'for k in range(12 if mode=='cert48'else 1,50)}
test(set(data[0])==expected_fields,'assignment fields')
def validate(name,chain):
    prev=None;cum=inner=ties=bonus=0
    test(set(chain)==set(range(min(chain),50)),'missing K')
    for k in range(49,min(chain)-1,-1):
        cur=chain[k];key=name,k;used.add(key)
        info=metrics(k,cur)
        if name!='free' and k<49:test(info['final_cells']==48,key)
        if name=='free' and k<=26 and k>=12:test(info['final_cells']>48,key)
        a,b,t,u=movement(prev,cur,name in ('free','cert48'))if prev else (0,0,0,0)
        if u or t:
            print('  tie diagnostic',name,k+1,'->',k,'parent first',a,'inner range',b,b+t,'total-only optimum',a+b-u,'delta',u)
        cum+=a;inner+=b;ties+=t;bonus+=u
        compare(states[key],dict(K=k,step_parent=a,step_inner=b,step_total=a+b,cum_parent=cum,cum_inner=inner,cum_total=cum+inner,**info),['path'])
        prev=cur
    print('PASS',name,'rows',len(chain),'parent',cum,'inner',inner,'total',cum+inner)
    if name in ('free','cert48'):print('  sum of optimal inner moves over tied parent choices ranges from',inner,'to',inner+ties,'total-first optimum',cum+inner-bonus,'lower by',bonus)
    return cum

for mode in ('free','cert48','hub','small','edge'):
    low=12 if mode=='cert48'else 1
    chain={k:(col(data,f'{mode}_G{k}'),col(data,f'{mode}_C{k}'))for k in range(49,low-1,-1)}
    if mode in ('free','cert48'):test(chain==(known if mode=='free'else cert),mode+' source assignments')
    else:
        test(chain[49]==(start,start) and chain[48]==(fixed,fixed),mode+' start')
        active={x:{x}for x in size}
        for k in range(47,0,-1):
            sizes={x:sum(size[v]for v in contents)for x,contents in active.items()}
            def policy(ab):
                x,y=ab
                edges=sum(cost(a,b)for a in active[x]for b in active[y])
                if mode=='small':return sizes[x],edges,sizes[y],x,y
                return edges,sizes[x],sizes[y],x,y
            a,b=(order[47-k],hub)if mode=='hub'else min(itertools.permutations(active,2),key=policy)
            active[b]|=active.pop(a)
            owner={v:x for x,contents in active.items()for v in contents}
            test(chain[k]==(tuple(owner[v]for v in fixed),fixed),(mode,k,'merge policy'))
    validate(mode,chain)

plans=readfile(HERE/'dest_plan.csv')
ends=readfile(HERE/'destinations.csv')
test(len(plans)==48*48 and len(ends)==48 and {int(r['K'])for r in ends}==set(range(1,49)),'destination coverage')
stops={40,32,27,26,24,23,20,16,15,12,10,7,5,3,2}
intermediate=0
for row in ends:
    k=int(row['K'])
    part=[v for v in plans if int(v['K'])==k]
    plan={int(v['cell']):int(v['parent'])for v in part}
    test(len(part)==48 and set(plan)==set(size) and set(plan.values())==set(order[48-k:]),'terminal destinations')
    val,seed,solve=repeat_search(k)
    test((val,seed,solve)==(int(row['initial_I']),int(row['seed']),plan),(k,'search mismatch'))
    closed={int(r['closed_at_K']):int(r['cell'])for r in part if r['closed_at_K']}
    test(len(closed)==sum(bool(r['closed_at_K']) for r in part) and closed=={47-rank:a for rank,a in enumerate(order[:48-k])},'closure sequence')
    test(all(plan[a]==a for a in order[48-k:]),'hub reuse')
    chain={49:(start,start),48:(fixed,fixed)}
    moved=2
    for level in range(47,k-1,-1):
        a=closed[level];b=plan[a]
        g0=chain[level+1][0]
        nextg=tuple(b if v==a else v for v in g0)
        chain[level]=nextg,fixed
        test(sum(x!=y for x,y in zip(g0,nextg))==size[a] and size[a]<=g0.count(b),'one move to surviving parent')
        moved+=size[a]
        metadata=metrics(level,chain[level])
        test(metadata['final_cells']==48 and metadata['extra']==48-level and metadata['initial_I']>=internal(g0)[0],'intermediate stop plan')
        intermediate+=1
    last=metrics(k,chain[k])
    compare(row,dict(K=k,cumulative_moves=moved,seed=seed,**{key:last[key]for key in ('initial_I','initial_C','final_I','final_C','extra','final_cells')}))
    if k in stops:test(validate('stop'+str(k),chain)==moved,'path endpoint')
test(used==set(states),'unexpected rows')
print('PASS all',len(states),'saved path rows, 48 destinations and',len(plans),'cell plans')
print('PASS',intermediate,'closure states after common K49 and K48 starts,',48*32,'candidate replays')
print('PASS',assignments_checked,'assignment calls including singleton blocks, exact integer dual check for nontrivial assignments')
print('No optimality claim about the best 32-seed search score or physical movement.')

