"""Independent audit of the all-K main movement bound, frozen K49 start.
Python 3.10+, standard library only. Does not read any solver output.
Stepwise main groups retain distinct names; a closed name never returns.
"""
from collections import Counter, defaultdict
from csv import DictReader
from hashlib import sha256
from io import StringIO
from itertools import combinations
from pathlib import Path
from zipfile import ZipFile

def check(ok, why):
    if not ok: raise ValueError(why)
root=Path(__file__).resolve().parent.parent
p="ccn-storage-3c6763fdda568a391aeff0b4734d389576505b3e"
file=root/"00_source"/(p+".zip")
check(sha256(file.read_bytes()).hexdigest()=="ad1c73301baa8277dc7026714b2ca6909881a0c79134a79be06fe1d51fb537ee","source")
with ZipFile(file) as z:
    def rows(name):
        return list(DictReader(StringIO(z.read(p+"/"+name).decode("utf-8-sig"))))
    chemistry={v["id"]:set(v["groups"].split(";")) for v in rows("data/materials.csv")}
    start={v["id"]:int(v["K49"]) for v in rows("certificates/allocations/minimum.csv")}
    bad={frozenset((v["group_a"],v["group_b"])) for v in rows("data/group_pairs.csv") if v["compatibility"]=="Incompatible"}
check(len(start)==767 and set(start)==set(chemistry) and len(set(start.values()))==49,"source membership")
conflict={x:set() for x in start}
for x,y in combinations(start,2):
    if any(frozenset((a,b)) in bad for a in chemistry[x] for b in chemistry[y]):
        conflict[x].add(y)
        conflict[y].add(x)
check(sum(map(len,conflict.values()))==2*100662,"edges")
def invert(assignment):
    result=defaultdict(set)
    for rec,group in assignment.items():result[group].add(rec)
    return dict(result)
V=invert(start)
U=set(V)
sizes=Counter(start.values())
one={g for g in U if sizes[g]==1}
free={x:{g for g in U if V[g].isdisjoint(conflict[x])} for x in start}
check(len(one)==17 and all(start[x] in free[x] for x in start),"singleton count / K49")
check(all(free[next(iter(V[g]))]=={g} for g in one),"no singleton has direct destination")
maxmass=[sum(sorted(sizes.values(),reverse=True)[:k]) for k in range(50)]
L=[len(start)-v for v in maxmass]
# A final retained-label set R forces at least one move for every record
# originally outside it. At K=48 every label now has just one cell. Even a 
# perfect cheap path has to admit this K=48 step. Lower bound proof only
# tests necessary conditions, never the sufficiency of the relaxation.
# A. For k>=32, equality with L requires all eventually closed labels to
# be singletons. At step 1 a singleton necessarily moves to another label.
# Going to a non-survivor needs a second move; going to a survivor would
# create a conflict because no survivor's resident is allowed to leave.
check(all(L[k]==49-k for k in range(32,49)),"k>=32")
# B. For remaining k, independently enumerate survival sets by equal-size
# strata. Count them separately by a generating recurrence on all labels.
by_size=defaultdict(list)
for g in sorted(U):by_size[sizes[g]].append(g)
layers=sorted(by_size.items(),reverse=True)
dp=Counter({(0,0):1})
for g in U:
    dp.update({(n+1,s+sizes[g]):count for (n,s),count in dp.items()})
def candidates(k,loss):
    def visit(i,needed,remaining,kept):
        if not needed:
            if remaining<=0:yield kept
            return
        if i==len(layers):return
        w,labels=layers[i]
        if needed*w<remaining:return
        for h in range(min(len(labels),needed),-1,-1):
            for subset in combinations(labels,h):
                yield from visit(i+1,needed-h,remaining-w*h,kept|set(subset))
    yield from visit(0,k,maxmass[k]-loss,set())

def eliminate(R,spare,stat):
    nonR=U-R
    forced={g:{x for x in V[g] if not free[x]&R} for g in nonR}
    # A closure with no special event would have to send all its members
    # to unchanged R labels. Ignore mutual conflicts between incoming records.
    check(all(forced.values()),("direct not excluded",sorted(R)))
    stat['tested']+=len(nonR)
    if spare==0:return
    check(spare==1,"remaining budget")
    # First-step costs relative to one required move for each non-R original:
    # nonR -> R: 0; nonR -> other nonR: 1; R -> R: 1; R -> nonR: 2.
    # Case B1. One forced record can move to a temporary label h outside R
    # only if every incompatible original in h can directly vacate h for R.
    for g in nonR:
        if len(forced[g])>1:continue
        x=next(iter(forced[g]))
        for h in nonR-{g}:
            stat["temp"]+=1
            check(any(not free[y]&R for y in V[h]&conflict[x]),("temporary not excluded",sorted(R),g,x,h))
    # Case B2. Actually displace one R member to a distinct compatible R
    # label. Test all closures again. A previously blocked record must now
    # fit the donor label; the receiving label cannot have become easier.
    for donor in R:
        for x in V[donor]:
            for recipient in (free[x]&R)-{donor}:
                rest=V[donor]-{x}
                for g,blocked in forced.items():
                    stat["relocate"]+=1
                    check(any(not conflict[y].isdisjoint(rest) for y in blocked),
                          ("displacement not excluded",sorted(R),g,donor,x,recipient))
print("PASS independent source reconstruction, 767 records, 100662 edges, 17 unmergeable singleton groups")
print("PASS k=32..48: singleton argument excludes L")
for k in range(1,32):
    loss=int(k<=17)
    stat=Counter()
    for R in candidates(k,loss):
        mass=sum(sizes[g]for g in R)
        check(len(R)==k and maxmass[k]-loss<=mass<=maxmass[k],"stratum")
        stat["states"]+=1
        eliminate(R,loss+mass-maxmass[k],stat)
    check(stat["states"]==sum(dp[k,maxmass[k]-s]for s in range(loss+1)),("DP",k))
    print("k",k,"excluded <=",L[k]+loss,"R",stat["states"],"closures",stat["tested"],"temporary checks",stat["temp"],"R displacements",stat["relocate"])
# Construct a single feasible path for every k, without using a saved result.
# K48 labels themselves define final cells at all subsequent k.
cell=start.copy()
check(cell["T0752"]==42 and cell["T0749"]==22,"first step")
cell.update(T0752=22,T0749=14)
blocks=invert(cell)
check(len(blocks)==48 and all(not conflict[x]&blocks[cell[x]] for x in start),"48-cell certificate")
now=cell.copy()
cost=sum(start[x]!=cell[x]for x in start)
for k in range(48,0,-1):
    parts=invert(now)
    check(len(parts)==k and len(set(zip(now.values(),cell.values())))==48,("refinement",k))
    expect=L[k]+(1 if k>=18 else 2)
    check(cost==expect,("objective mismatch",k,cost,expect))
    print("witness k",k,"L",L[k],"M",cost,"cells",len(blocks),"I_final",0)
    if k>1:
        small=min(parts,key=lambda g:(len(parts[g]),g))
        large=max(parts,key=lambda g:(len(parts[g]),g))
        check(small!=large,"distinct groups")
        for x in parts[small]:now[x]=large
        cost+=len(parts[small])
print("PASS all 48 endpoints, one path, M=L+1 at k=18..48 and M=L+2 at k=1..17")
print("Scope: fixed K49 source, K48 onward 48 conflict-free child cells, no capacity limits, cumulative main record moves only.")

