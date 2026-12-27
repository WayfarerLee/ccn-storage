"""Verify all 12--14 conditional integer price certificates independently.

Usage: python -B independent12_14.py REPOSITORY exact12_14.json [workers]
Only graph reconstruction and the three branch domains come from the public
independent.py. This script reads no optimizer output other than the certificate.
A check is done over arbitrary choices of the 16 multi-record fixed cells H, a
number q of singleton cells C (clique), and freely assignable twin classes U.
"""
from pathlib import Path
from collections import defaultdict
from itertools import combinations
from functools import lru_cache
import json,sys,hashlib,os
from concurrent.futures import ProcessPoolExecutor

HERE=Path(__file__).resolve().parent

def need(ok, msg):
    if not ok:
        raise ValueError(msg)

def unique(items):
    out={}
    for k,v in items:
        need(k not in out, 'duplicate key '+k)
        out[k]=v
    return out

def integer(x):
    return type(x) is int and x>=0

@lru_cache(None)
def graph(root):
    sys.path.insert(0,str(Path(root)/'followup'/'isolation'))
    from independent import load, branch_domains
    g,anchors=load(Path(root))
    need(len(g)==767 and sum(map(len,g.values()))==201324,'graph size')
    need(len(anchors)==48 and all(a in g[b] for a,b in combinations(anchors,2)),'clique')
    branches=branch_domains(g,anchors)
    need(set(branches)=={('T0752',),('T0798','T0681'),('T0798','T0738')},'bad branches')
    return g,anchors,branches

@lru_cache(None)
def compressed(root,branch):
    g,A,branches=graph(root)
    domains=branches[branch]
    fixed={h:[]for h in A}
    twins=defaultdict(list)
    for v,edges in g.items():
        d=domains[v]
        need(d and set(d)<=A,'domain '+v)
        if len(d)==1:
            fixed[next(iter(d))].append(v)
        else:
            twins[frozenset(edges)].append(v)
    H=sorted(h for h in A if len(fixed[h])>1)
    C=sorted(A-set(H))
    need(len(H)==16 and len(C)==32 and all(h in fixed[h] for h in A),'anchors')
    need(all(set(C)<=g[v] for h in H for v in fixed[h]),'H-C complete')
    U=[lst[0] for lst in twins.values()]
    group={**fixed,**{lst[0]:lst for lst in twins.values()}}
    for a in U:
        need(all(domains[a]==domains[v] for v in group[a]),'twin domain')
    labels=H+C+U
    fragments=[set(group[a])for a in labels]
    e=[[sum(len(g[v]&b) for v in a) for b in fragments]for a in fragments]
    need(all(not row[i]for i,row in enumerate(e)) and sum(map(sum,e))==201324,'partition edge count')
    d=[sum(1<<j for j,a in enumerate(H+C)if a in domains[v])for v in labels]
    need(all(not(e[i][j])for i in range(48,len(labels))for j in range(48)if d[i]>>j&1),'invalid domain')
    return labels,e,d,[len(x)for x in fragments]

def verify_leaf(task):
    root,branch,k,path,rules,leaf=task
    labels,e,d,sizes=compressed(root,branch)
    ids={x:i for i,x in enumerate(labels)}
    unit,cap,wt,triples=(leaf[x]for x in ('scale','limit','weights','triples'))
    need(integer(unit)and unit>0 and integer(cap),'scale and limit')
    need(all(x in ids and integer(z)for x,z in wt.items()),'invalid weight')
    p=[wt.get(x,0)for x in labels]
    terms=[]
    for val,*names in triples:
        indices=[ids[v]for v in names]
        need(integer(val)and len(set(indices))==len(indices)==3 and
             all(i<16 or i>=48 for i in indices),'invalid triple')
        terms.append((sum(1<<i for i in indices),val))
    same,apart=[],[]
    for pair,equal in rules:
        i,j=[ids[x]for x in pair]
        need(i!=j and max(i,j)<16,'bad branch split')
        (same if equal else apart).append((1<<i)|(1<<j))
    gross=sum(p)-sum(z for m,z in terms)-k*cap
    lb=-(-gross//unit)
    M=[[unit*v for v in row]for row in e]
    H=range(16); C=range(16,48)
    U=[i for i in range(48,len(p))if p[i]>0]
    # Cheap q-dependent upper bound on a class's gain. Its real assignment
    # sees at least the q smallest interactions with distinct C anchors.
    qmin={}
    for i in U:
        qmin[i]=[0]
        for v in sorted(M[i][16:48]):
            qmin[i].append(v+qmin[i][-1])
    cp=sorted(p[16:48],reverse=True)
    cbase=[0]
    for t,x in enumerate(cp):
        cbase.append(cbase[-1]+x-unit*t)
    nodecount=checks=eligible=considered=0
    # A violation must still have a valid assignment of all selected U.
    # In testing feasibility we select each needed C explicitly. The other
    # q - |needed| are optimistically filled by their greatest net values.
    def possible(mask,selected,t,net,needed):
        nonlocal checks
        checks+=1
        uniq=sorted(range(32),key=lambda j:-net[j])
        @lru_cache(None)
        def enough(required):
            left=t-required.bit_count()
            if left<0:return False
            total=0
            for j in uniq:
                if (required>>j)&1:
                    total+=net[j]
                elif left:
                    left-=1
                    total+=net[j]
            return total>=needed
        # Values of a chosen singleton with their required set recomputed.
        if not enough(0):return False
        options={}
        for a in selected:
            anchors=d[a]&mask
            new=d[a]>>16 if t else 0
            while new:
                u=new&-new
                new-=u
                if enough(u):anchors|=u<<16
            if not anchors:return False
            options[a]=anchors
        def place(remaining,req):
            if not remaining:return True
            i=min(remaining,key=lambda u:remaining[u].bit_count())
            choices=remaining[i]
            while choices:
                color=choices&-choices
                choices-=color
                nr=req|(color>>16)
                if not enough(nr):continue
                other={}
                for j,a in remaining.items():
                    if i==j:continue
                    m=a&~color if M[i][j]else a
                    if not m:break
                    other[j]=m
                else:
                    if place(other,nr):return True
            return False
        return place(options,0)
    by_item={i:[(m,z)for m,z in terms if m>>i&1]for i in U}
    def visit(mask,selected,bits,value,net,t,rest):
        nonlocal nodecount
        nodecount+=1
        potential=value+sum(sorted(net,reverse=True)[:t])
        room=sum(w for i,w in rest)
        if potential+room<=cap:return
        if potential>cap:
            # At least one more point is required, as all quantities are integers.
            if possible(mask,selected,t,net,cap+1-value):
                raise ValueError(('score violation',k,branch,path,mask,selected,t,potential,cap))
            # Infeasibility at this score does not rule out larger U sets:
            # their own weights may make a less favorable choice of C affordable.
        for pos,(i,gain)in enumerate(rest):
            if potential+room<=cap:break
            room-=gain
            # gain contains qmin only for the relaxed potential, not the true score.
            penalty=sum(z for m,z in by_item[i] if (bits&m).bit_count()==1)
            later=[(j,w-M[i][j])for j,w in rest[pos+1:] if w>M[i][j]]
            if potential+gain-penalty+sum(w for j,w in later)<=cap:continue
            adjusted=[u-v for u,v in zip(net,M[i][16:48])]
            visit(mask,selected+(i,),bits|(1<<i),value+gain+qmin[i][t]-penalty,adjusted,t,later)
    # Exhaustively visit all H choices. A same split admits neither or both;
    # an apart split forbids the pair together in any one parent group.
    def process(mask,fixed_cost,volume,gains):
        nonlocal eligible,considered
        if any(mask&m and (mask&m)!=m for m in same) or any(mask&m==m for m in apart):
            return
        eligible+=1
        value=fixed_cost-sum(z for m,z in terms if (mask&m).bit_count()>=2)
        charge=unit*volume
        rest=[(i,x)for i,x in gains if d[i]&(mask|(((1<<32)-1)<<16))]
        if value+sum(w for i,w in rest)+max(v-charge*t for t,v in enumerate(cbase))<=cap:return
        considered+=1
        net=[v-charge for v in p[16:48]]
        for t in range(33):
            if not t and not mask:continue
            avail=[(i,w-qmin[i][t]) for i,w in rest if w>qmin[i][t]and(t or d[i]&mask)]
            if value+cbase[t]-charge*t+sum(w for i,w in avail)<=cap:continue
            avail.sort(key=lambda z:-z[1])
            visit(mask,(),mask,value-unit*t*(t-1)//2,net,t,avail)
    def heavy(start,mask,fixed_cost,volume,gains):
        process(mask,fixed_cost,volume,gains)
        for i in range(start,16):
            gain=p[i]-sum(M[i][j]for j in range(i)if mask>>j&1)
            new=[(v,z-M[i][v])for v,z in gains if z>M[i][v]]
            heavy(i+1,mask|(1<<i),fixed_cost+gain,volume+sizes[i],new)
    heavy(0,0,0,0,[(i,p[i])for i in U])
    return dict(branch=branch,k=k,path=path,bound=lb,num=gross,den=unit,eligible=eligible,
                considered=considered,nodes=nodecount,checks=checks)

def tasks(root,cert):
    rows=json.loads(Path(cert).read_text(encoding='utf-8-sig'),object_pairs_hook=unique)
    keys=set()
    def enumerate_tree(tree,path,rules):
        if 'pair'in tree:
            need(set(tree)=={'pair','same','apart'},'incomplete split')
            for key in ('same','apart'):
                yield from enumerate_tree(tree[key],path+key[0],rules+[(tree['pair'],key=='same')])
        else:
            need(set(tree)=={'scale','limit','weights','triples'},'bad leaf')
            yield (str(root),branch,k,path,rules,tree)
    for item in rows:
        branch=tuple(item['branch']);k=item['k']
        need((branch,k) not in keys and type(k)is int,'duplicate or invalid case')
        keys.add((branch,k))
        yield from enumerate_tree(item['tree'],'',[])
    need(keys=={(b,k)for b in graph(str(root))[2]for k in (12,13,14)},'missing cases')

def main():
    root=Path(sys.argv[1]).resolve()
    cert=Path(sys.argv[2]).resolve()
    todo=list(tasks(root,cert))
    count=int(sys.argv[3]) if len(sys.argv)>3 else 1
    print('Input SHA256',hashlib.sha256(cert.read_bytes()).hexdigest(),flush=True)
    print('Testing',len(todo),'leaves',flush=True)
    result=defaultdict(list)
    if count>1:
        pool=ProcessPoolExecutor(max_workers=count)
        records=pool.map(verify_leaf,todo)
    else:
        records=map(verify_leaf,todo)
    for row in records:
        print('PASS',row,flush=True)
        result[row['k']].append(row['bound'])
    if count>1:pool.shutdown()
    print('PROVED conditional lower bounds', {k:min(result[k])for k in sorted(result)},flush=True)
if __name__=='__main__': main()
