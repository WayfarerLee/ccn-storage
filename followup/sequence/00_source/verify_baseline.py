"""Check the 49 refinements, their lower certificates, direct merges and CHI reversals. Standard library only."""
from pathlib import Path
from fractions import Fraction
from collections import Counter, defaultdict
from itertools import combinations
import csv, hashlib, io, json, sys, zipfile
base=Path(__file__).resolve().parent
commit='3c6763fdda568a391aeff0b4734d389576505b3e'
prefix='ccn-storage-'+commit
src=Path(sys.argv[1]) if len(sys.argv)>1 else base/(prefix+'.zip')
def test(cond,what):
    if not cond:raise ValueError(what)
test(hashlib.sha256(src.read_bytes()).hexdigest()=='ad1c73301baa8277dc7026714b2ca6909881a0c79134a79be06fe1d51fb537ee','source')
z=zipfile.ZipFile(src)
def get(p,local=False):
    data=(base/p).read_bytes() if local else z.read(prefix+'/'+p)
    return list(csv.DictReader(io.StringIO(data.decode('utf-8-sig'))))
def index(rows):
    out={r['id']:r for r in rows}
    test(len(out)==len(rows)==767,'unique records')
    return out
records=index(get('data/materials.csv'))
primary=index(get('certificates/allocations/minimum.csv'))
split=index(get('certificates/allocations/one_cell.csv'))
final=index(get('refinements.csv',True))
test(set(records)==set(primary)==set(split)==set(final),'ID alignment')
pair={frozenset((r['group_a'],r['group_b'])):r['compatibility']for r in get('data/group_pairs.csv')}
group={x:r['groups'].split(';') for x,r in records.items()}
edges=set();caution=set()
for x,y in combinations(sorted(records),2):
    labels={pair[frozenset((a,b))]for a in group[x]for b in group[y]}
    if 'Incompatible' in labels:edges.add((x,y))
    elif 'Caution' in labels:caution.add((x,y))
test(len(edges)==100662 and len(caution)==69169,'edge counts')
N={x:set()for x in records}
for x,y in edges:N[x].add(y);N[y].add(x)
proof=get('parent_proofs.csv',True)
bounds={(int(v['K']),v['parent']):v for v in proof}
test(len(proof)==len(bounds)==1225,'parent rows')
summaries={int(r['K']):r for r in get('K49.csv',True)}
trans={int(r['start_K']):r for r in get('transitions.csv',True)}
after={int(r['K']):r for r in get('one_cell.csv',True)}
def chi(label):
    count=Counter(label.values())
    I=Counter(label[x] for x,y in edges if label[x]==label[y])
    C=Counter(label[x] for x,y in caution if label[x]==label[y])
    scores=[Fraction(100*(2*I[a]+C[a]),n*(n-1)) for a,n in count.items()if n>1]
    return sum(I.values()),sum(C.values()),sum(scores)/len(scores),max(scores)
total=odd=direct=tied=trials=mean=maxup=0
for k in range(1,50):
    key='K'+str(k)
    v={x:primary[x][key] for x in primary}
    c={x:final[x][key] for x in final}
    parents=defaultdict(set)
    for x,a in v.items():parents[a].add(x)
    test(len(parents)==k and len(set(c.values()))==len(set(zip(v.values(),c.values())))==int(summaries[k]['final_cells']),k)
    test(all(c[x]!=c[y] for x,y in edges),('internal conflict',k))
    for a,items in parents.items():
        b=bounds[k,a]
        h=len({c[x]for x in items})
        test(h==int(b['cells']) and len(items)==int(b['members']),('partition',k,a))
        if b['odd_cycle_ids']:
            p=b['odd_cycle_ids'].split(';')
            test(h==3 and len(p)>=3 and len(set(p))==len(p) and len(p)%2 and set(p)<=items and all(y in N[x]for x,y in zip(p,p[1:]+p[:1])),('odd cycle',k,a))
            odd+=1
        else:
            p=b['clique_ids'].split(';')
            test(len(p)==len(set(p))==h and set(p)<=items and all(y in N[x]for x,y in combinations(p,2)),('clique',k,a))
        total+=1
    I,C,avg,high=chi(v)
    test(I==int(summaries[k]['initial_I']) and C==int(summaries[k]['initial_C']),k)
    if 2<=k<=47:
        moved={x for x in records if split[x][key]=='1'}
        test(len({v[x]for x in moved})==1 and not any(N[x]&moved for x in moved),('one cell',k))
        i2,c2,avg2,high2=chi({x:('new'if x in moved else v[x])for x in v})
        test(i2==int(after[k]['I_after']) and i2<I and (avg2>avg)==int(after[k]['mean_up']) and (high2>high)==int(after[k]['max_up']),('CHI',k))
        weights=Counter()
        for pairs,points in [(edges,2),(caution,1)]:
            for x,y in pairs:
                if v[x]==v[y] and ((x in moved)==(y in moved)):weights[v[x]]+=points
        frozen=[Fraction(100*weights[g],len(block)*(len(block)-1))for g,block in parents.items()if len(block)>1]
        fixed=sum(frozen)/len(frozen)
        test(fixed<avg and round(float(fixed),5)==float(after[k]['fixed_denominator_after']),('denominator',k))
        mean+=int(avg2>avg);maxup+=int(high2>high)
    retained={(x,y)for x,y in edges if v[x]==v[y]}
    if k>1:
        row=trans[k]
        prices=[sum(len(N[x]&parents[b])for x in parents[a])for a,b in combinations(parents,2)]
        trials+=len(prices)
        values=(I+min(prices),I+min(prices)-prevI,len(old-retained),len(retained-old),len(old&retained))
        test(values==tuple(int(row[s])for s in ['best_merge_cost','best_merge_gap','I_added','I_removed','I_retained']),('delta',k))
        merges=all(len({prev[x]for x in part})==1 for part in parents.values())
        test(int(row['merge_only'])==int(merges),('merge',k))
        direct+=int(merges);tied+=int(values[1]==0)
    prev=v;prevI=I;old=retained
alt=index(get('certificates/allocations/other.csv'))
iv,cv,avg,mx=chi({x:v['mean_K3']for x,v in alt.items()})
test((iv,cv,round(float(avg),2),round(float(mx),2))==(76674,65580,13.86,41.59),'K3 counterexample')
print('PASS 46 fixed denominator decreases and K=3 CHI counterexample')
test((total,odd,direct,tied,trials,mean,maxup)==(1225,3,5,16,19600,12,3),'totals')
print('PASS 767 records, 49 layouts, 1225 groups, 1222 clique and 3 odd-cycle bounds, 0 incompatible pairs in final cells')
print('PASS 19600 direct merges, 5 exact next layouts, 16 matching next costs, 32 strictly higher costs')
print('PASS 46 one-cell comparisons, incompatible count fell in all 46 cases, 12 higher mean CHI, 3 higher maximum CHI')

