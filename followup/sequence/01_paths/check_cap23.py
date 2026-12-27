"""Integer-only verification of seven uniform child caps from frozen public records."""
import csv, json, io, hashlib
from zipfile import ZipFile
from collections import Counter,defaultdict
from itertools import combinations
from pathlib import Path
def require(ok,why):
    if not ok:raise ValueError(why)
p=Path(__file__).resolve().parent
src=next((p.parent/'00_source').glob('ccn-storage-*.zip'))
require(hashlib.sha256(src.read_bytes()).hexdigest()=='ad1c73301baa8277dc7026714b2ca6909881a0c79134a79be06fe1d51fb537ee','zip')
with ZipFile(src)as z:
    def read(n):return csv.DictReader(io.StringIO(z.read(src.stem+'/'+n).decode('utf-8-sig')))
    old={r['id']:int(r['K49'])for r in read('certificates/allocations/minimum.csv')}
    mat={r['id']:r['groups'].split(';')for r in read('data/materials.csv')}
    rules={frozenset((r['group_a'],r['group_b'])):r['compatibility']for r in read('data/group_pairs.csv')}
cell=dict(old,T0752=22,T0749=14)
sizes=Counter(cell.values());order=sorted(sizes,key=lambda x:(sizes[x],x))
drop=order[:25];keep=order[25:]
require(len(mat)==767 and set(mat)==set(cell) and len(keep)==23 and sizes[drop[-1]]==7 and sizes[keep[0]]==10,'cut')
D=Counter();C=Counter()
for x,y in combinations(mat,2):
    a,b=sorted([cell[x],cell[y]])
    c={rules[frozenset((i,j))]for i in mat[x]for j in mat[y]}
    if 'Incompatible'in c:D[a,b]+=1
    elif 'Caution'in c:C[a,b]+=1
require(all(x!=y for x,y in D)and len(D)==1128 and sum(D.values())==100662 and sum(C.values())==69169,'matrix')
def edge(x,y):return D[min(x,y),max(x,y)]
def unpack(m):return {int(k):v for k,v in m.items()}
rlist=list(csv.DictReader((p/'cap23_paths.csv').read_text('utf-8-sig').splitlines()))
lookup={(r['path'],int(r['K'])):r for r in rlist}
proof=json.loads((p/'cap23.json').read_text('utf8'))
require([a['cap']for a in proof]==list(range(3,10))and len(lookup)==len(rlist)==189,'proofs')
for pr in proof:
    q=pr['cap'];scale=pr['scale']
    price=unpack(pr['prices']);discount=unpack(pr['discount']);dest=unpack(pr['plan'])
    require(set(price)==set(dest)==set(drop)and set(discount)==set(keep)and set(dest.values())<=set(keep),'indices')
    require(type(scale)==int and scale>0 and all(type(x)==int for x in list(price.values())+list(discount.values())),'integer')
    # For each recipient, verify all possible subsets. Items whose marginal contribution
    # at the empty set is <=0 cannot increase gain, since every interaction is nonnegative.
    # Equivalent items have equal prices and identical rows with diagonal filled by 1.
    twins=defaultdict(list)
    for x in drop:twins[price[x],tuple(edge(x,y)if y!=x else 1 for y in order)].append(x)
    def all_sums(i,chosen,gain):
        if i==len(classes)or len(chosen)==q-1:
            require(gain<=discount[h],('dual',q,h,chosen,gain))
            return 1
        group=classes[i];tested=0
        for j in range(min(len(group),q-1-len(chosen))+1):
            if j:
                x=group[j-1]
                gain+=price[x]-scale*(edge(x,h)+sum(edge(x,y)for y in chosen))
                chosen=chosen+[x]
            tested+=all_sums(i+1,chosen,gain)
        return tested
    tested=0
    for h in keep:
        classes=[v for v in twins.values()if price[v[0]]>scale*edge(h,v[0])]
        tested+=all_sums(0,[],0)
    lower=(sum(price.values())-sum(discount.values())+scale-1)//scale
    require(lower==pr['lower']==pr['attained'],'duality')
    parent={x:x for x in order};total=0;prev=old
    for k in range(49,22,-1):
        if k==49:
            require(int(lookup['cap'+str(q),49]['cum_total'])==0,'start')
            continue
        if k<48:
            a=drop[47-k];parent[a]=dest[a]
        split=Counter(parent.values());now={v:parent[cell[v]]for v in cell}
        step=sum(prev[v]!=now[v]for v in now);total+=step;prev=now
        r=lookup['cap'+str(q),k]
        I=sum(d for (x,y),d in D.items()if parent[x]==parent[y])
        caution=sum(d for (x,y),d in C.items()if parent[x]==parent[y])
        require(len(split)==k and max(split.values())<=q and step==(2 if k==48 else sizes[a]),'step')
        metrics=[step,0,step,total,0,total,I,caution,48-k,48,0,sum(C[x,x]for x in order),max(Counter(now.values()).values()),max(split.values())]
        require(metrics==list(map(int,list(r.values())[2:])),('path',q,k))
    require(I==lower and total==41,('witness',q))
    print('PASS cap',q,'lower = feasible I',I,'distinct subset tests',tested,'moves',total,'post I 0')
print('PASS 7 conditional bounds, 182 transitions, fixed 48-cell partition and fixed 23 recipients')
