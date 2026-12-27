"""Additional checks using raw archive records, explicit certificates, and exhaustive subsets modulo twins."""
import csv,itertools,json,io,hashlib,zipfile,sys
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np
from scipy.optimize import linear_sum_assignment
p=Path(__file__).resolve().parent
zipname=next((p.parent/'00_source').glob('ccn-storage-*.zip'))
def ok(c,v):
    if not c:raise ValueError(v)
ok(hashlib.sha256(zipname.read_bytes()).hexdigest()=='ad1c73301baa8277dc7026714b2ca6909881a0c79134a79be06fe1d51fb537ee','source')
z=zipfile.ZipFile(zipname)
def read(n,orig=False):
    b=z.read(zipname.stem+'/'+n)if orig else (p/n).read_bytes()
    return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
def wr(name,rows):
    with (p/name).open('w',encoding='utf-8-sig',newline='')as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
mat=read('data/materials.csv',True)
ids=[r['id']for r in mat];n=len(ids)
rules={frozenset([r['group_a'],r['group_b']]):r['compatibility']for r in read('data/group_pairs.csv',True)}
grp=[r['groups'].split(';')for r in mat]
edges=[];warn=[]
for x,y in itertools.combinations(range(n),2):
    levels={rules[frozenset((a,b))]for a in grp[x]for b in grp[y]}
    if 'Incompatible'in levels:edges.append((x,y))
    elif 'Caution'in levels:warn.append((x,y))
X,Y=np.array(edges).T;T,U=np.array(warn).T
def I(v):return int(sum(v[X]==v[Y]))
def C(v):return int(sum(v[T]==v[U]))
def vector(r,m):
    ok([a['id']for a in r]==ids,'id order')
    return np.array([int(a[m])for a in r])
def overlap(v,w):
    a=np.zeros((1+int(v.max()),1+int(w.max())),int);np.add.at(a,(v,w),1)
    i,j=linear_sum_assignment(-a);return n-int(a[i,j].sum())
orig=read('certificates/allocations/minimum.csv',True)
base=vector(orig,'K49')
given=read('certificates/allocations/other.csv',True)
target=vector(given,'final48_K23')
dr=read('assignments.csv')
W=vector(dr,'hub_G48')
D=Counter(tuple(sorted((int(W[x]),int(W[y]))))for x,y in edges)
def w(i,j):return D[tuple(sorted((i,j)))]
ok(len(D)==1128 and all(a!=b for a,b in D),'complete')
order=sorted(map(int,set(W)),key=lambda a:(int(sum(W==a)),a))
proof=json.loads((p/'slot_duals23.json').read_text('utf8'));rows=read('slot_bounds23.csv')
ok(len(proof)==23 and set(order[25:])=={v['h']for v in proof},'coverage')
ans=[]
for v,r in zip(proof,rows):
    h=v['h'];u=v['u'];m=len(v['others'])
    ok(v['others']+[u]+v['keep']==order and m==24 and h==int(r['destination']),'branch')
    cols=[(y,j)for y in v['keep']for j in range(m)]
    prices=[v['negative_slots'].get(str(j),0)for j in range(len(cols))]
    ok(len(v['rows'])==24 and all(type(x)==int and x<=0 for x in prices)and all(type(x)==int for x in v['rows']),'duals')
    for i,x in enumerate(v['others']):
        for j,(y,s)in enumerate(cols):
            ok(v['rows'][i]+prices[j]<=w(x,y)+(w(u,x)if y==h else 0)+s,'cost inequality')
    bound=sum(v['rows'])+sum(prices)+w(u,h);ans.append(bound)
    ok(bound==int(r['lower_I']),'slot value')
ok(min(ans)==151,'slot lower')
print('PASS 23 destinations and 304704 integer dual constraints, lower 151')
endpoints={}
for fn,arms in [('target23',['direct56','align56','pair56']),('trade23',['low_move','no_more_C','low_C'])]:
    summary=read(fn+'_paths.csv');data=read(fn+'_assignments.csv')
    for arm in arms:
        last=base;cum=0
        for k in range(49,22,-1):
            row,=[a for a in summary if a['path']==arm and int(a['K'])==k]
            a=vector(data,arm+'_G'+str(k));b=vector(data,arm+'_C'+str(k))
            ok(len(set(a))==k and len(set(b))==len(set(zip(a,b)))==max(k,48) and not I(b),'valid refinement')
            m=overlap(last,a);cum+=m
            if k==49:ok(np.array_equal(a,base),'departure')
            if k<=47:ok(np.array_equal(b,prev) and len(set(zip(last,a)))==k+1,'cell continuity')
            ok([int(row[f])for f in ('step_parent','step_inner','cum_total','initial_I','initial_C','final_C')]==[m,0,cum,I(a),C(a),C(b)],('score',arm,k))
            last=a;prev=b
        ok(np.array_equal(a[X]==a[Y],target[X]==target[Y])and I(a)==56,'terminal 56')
        endpoints[arm]=a,b
        print('PASS',arm,'moves',cum,'I',I(a),'C before',C(a),'C after',C(b))
front=read('trade23.csv');data=read('trade23_labels.csv')
for row in front:
    a=vector(data,row['option']+'_G');b=vector(data,row['option']+'_C')
    ok(len(set(a))==23 and len(set(b))==len(set(zip(a,b)))==48 and not I(b)and np.array_equal(a[X]==a[Y],target[X]==target[Y]),'front')
    need=overlap(base,b)+n-sum(max(Counter(b[a==i]).values())for i in set(a))
    ok((need,C(a),C(b))==tuple(int(row[j])for j in ['cum_moves','initial_C','final_C']),'pareto')
print('PASS options',len(front))
for tag in ['free','hub','edge','small']:endpoints[tag]=vector(dr,tag+'_G23'),vector(dr,tag+'_C23')
dest={int(r['cell']):int(r['parent']) for r in read('dest_plan.csv')if r['K']=='23'}
endpoints['stop23']=np.array([dest[int(t)]for t in W]),W
ok(I(endpoints['stop23'][0])==min(ans),'slot upper')
def curve(a,b):
    # Cells of equal size with identical weight vectors (diagonal completed by 1)
    # can be permuted. Enumerate the count selected in each such equivalence class.
    weight=Counter(tuple(sorted((int(b[x]),int(b[y]))))for x,y in edges if a[x]==a[y])
    size=Counter(b)
    def wt(x,y):return 1 if x==y else weight[tuple(sorted((x,y)))]
    table={0:(0,0)}
    for parent in sorted(set(a)):
        cells=sorted(set(b[a==parent]))
        group=defaultdict(list)
        for x in cells:group[(size[x],tuple(wt(x,y)for y in cells))].append(x)
        values=list(group.values());front={}
        for counts in itertools.product(*(range(len(x)+1)for x in values)):
            if sum(counts)==0:continue
            keep=[v for items,q in zip(values,counts)for v in items[:q]]
            budget=len(cells)-len(keep)
            score=sum(wt(u,v)for u,v in itertools.combinations(keep,2)),sum(size[x]for x in set(cells)-set(keep))
            front[budget]=min(front.get(budget,score),score)
        nxt={}
        for i,(x,y)in front.items():
            for j,(v,t)in table.items():
                val=x+v,y+t;nxt[i+j]=min(nxt.get(i+j,val),val)
        table=nxt
    return table
obs=read('budget23.csv');res=[]
for tag,(a,b)in endpoints.items():
    values=curve(a,b)
    for budget,(cost,m)in sorted(values.items()):
        res.append(dict(path=tag,extra=budget,residual_I=cost,secondary_from_unsplit=m))
        existing=[x for x in obs if x['path']==tag and int(x['extra'])==budget]
        if tag in ['pair56','low_move','low_C','no_more_C']:continue
        row,=existing
        moved=[int(x)for x in row['isolated_cell_ids'].split(';')if x]
        mask=np.isin(b,moved);lab=np.where(mask,b+500,a)
        ok((int(row['residual_I']),int(row['secondary_from_unsplit']))==(cost,m) and sum(mask)==m and len(set(lab))==23+budget and I(lab)==cost,'budget')
if sys.argv[1:]==['--check']:
    ok(read('all_budgets23.csv')==[{k:str(v) for k,v in r.items()} for r in res],'budget table mismatch')
elif not sys.argv[1:]:
    wr('all_budgets23.csv',res)
else:
    raise SystemExit('use --check for read-only replay')
print('PASS all',len(obs),'fixed-cell choices and',len(res),'optimal conditional scores')

