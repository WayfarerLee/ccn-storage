"""K23: certify the least initial I for a fixed minimal-movement cell policy.
Build chronology for the published and re-aligned target layouts, and check partial isolation budgets."""
from model import *
from paths import order,pack,write_path,keep48,schedule,merged
def disk(name):
    with (HERE/name).open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))

def slot_bound():
    drop=order[:25];keep=order[25:];u=drop[-1];others=drop[:-1];r=len(others)
    need(S[u]==7 and [S[i]for i in others]==[1]*16+[2]*8 and min(S[i]for i in keep)>7,'cut')
    branches=[];duals=[]
    for h in keep:
        # u placed in retained cell h. The j-th additional cell incurs >=j-1
        # new conflicts with other small incoming cells at that parent.
        cost=np.array([[D[x,y]+(D[x,u]if y==h else 0)+i for y in keep for i in range(r)]for x in others],dtype=int)
        rows,q=linear_sum_assignment(cost)
        need(np.array_equal(rows,np.arange(r)),'assignment')
        # Integral assignment dual. No tolerance or reliance on solver status for proof.
        v=np.zeros(cost.shape[1],int)
        for _ in range(r+1):
            a=cost[rows,q]-v[q]
            new=np.minimum(v,(cost-a[:,None]).min(axis=0))
            if np.array_equal(new,v):break
            v=new
        need((v<=0).all()and (a[:,None]+v<=cost).all()and a.sum()+v.sum()==cost[rows,q].sum(),'dual')
        ass={x:keep[int(q[i])//r]for i,x in enumerate(others)};ass[u]=h
        lower=int(a.sum()+v.sum()+D[u,h]);upper=icost(pack(ass))
        need(upper>=lower,'branch')
        branches.append(dict(large_cell=u,destination=h,lower_I=lower,feasible_I=upper))
        duals.append(dict(h=h,u=u,others=others,keep=keep,rows=a.tolist(),negative_slots={int(i):int(x)for i,x in enumerate(v)if x<0},assignment=q.tolist()))
    write('slot_bounds23.csv',branches)
    (HERE/'slot_duals23.json').write_text(json.dumps(duals,indent=1)+'\n',encoding='utf8')
    cost=min(b['lower_I']for b in branches)
    need(cost==151 and cost==min(b['feasible_I']for b in branches),'tight')
    print('PASS slot lower bound 151, 23 destinations with integral dual certificates; W fixed, 25 lightest labels closed, indivisible, no repeat moves.')

def route(g,c,paired=False):
    p=c.copy()
    e=weights(c)
    result={49:(base49,base49),48:(p,c)}
    for k in range(47,22,-1):
        alive=set(map(int,p));size=Counter(map(int,p))
        family={a:int(g[np.flatnonzero(p==a)[0]])for a in alive}
        opts=[]
        for f in sorted(set(family.values())):
            active=sorted(a for a in alive if family[a]==f)
            keeper=max(active,key=lambda a:(size[a],-a))
            for a,b in itertools.permutations(active,2):
                if paired:
                    if size[a]>size[b]:continue
                elif b!=keeper:continue
                opts.append((int(e[a,b]),size[a],a,b))
        _,_,a,b=min(opts);p=np.where(p==a,b,p)
        for x in alive-{a,b}:e[b,x]=e[x,b]=e[a,x]+e[b,x]
        result[k]=p,c
    need(matched(g,p)[0]==N,'terminal')
    return result

def curve(p,c,label):
    # K=23. Each final child is an indivisible block. The children kept separate must be internally
    # conflict-free; all other children of the same parent share one original space.
    # Compute each parent's exact frontier by branch-and-bound, then convolve over the parents.
    cost=weights(c) if max(c)<50 else None
    if cost is None:
        cost=np.zeros((max(c)+1,max(c)+1),int)
        np.add.at(cost,(c[I],c[J]),1);cost=cost+cost.T
    size=Counter(map(int,c));table={0:(0,0,())}
    for h in sorted(set(p)):
        cells=sorted(map(int,set(c[p==h])))
        m=len(cells)
        # Choose t cells to leave in the shared space, minimising I then the number of records separated.
        sub={}
        for t in range(1,m+1):
            best=[(10**9,10**9,())]
            def rec(selected,options,need_n,score,remain):
                if need_n==0:
                    aside=tuple(a for a in cells if a not in selected)
                    out=score,sum(size[a] for a in aside),aside
                    best[0]=min(best[0],out);return
                if len(options)<need_n:return
                # Every unchosen cell has an individual cost to selected ones.
                # Within each extension, every chosen point must see need_n-1 other points.
                bounds=[]
                for a in options:
                    weights_other=sorted(int(cost[a,b])for b in options if b!=a)
                    bounds.append(2*remain[a]+sum(weights_other[:need_n-1]))
                if score+(sum(sorted(bounds)[:need_n])+1)//2>best[0][0]:return
                # If the I lower bound ties, maximise the number kept in the shared space.
                if score+(sum(sorted(bounds)[:need_n])+1)//2==best[0][0]:
                    moved_lb=sum(size[a] for a in cells if a not in selected)-sum(sorted([size[a]for a in options],reverse=True)[:need_n])
                    if moved_lb>=best[0][1]:return
                if need_n==len(options):
                    rec(selected+options,[],0,score+sum(remain[a] for a in options)+sum(int(cost[a,b])for a,b in itertools.combinations(options,2)),{});return
                a=options[bounds.index(min(bounds))]
                rest=[b for b in options if b!=a]
                rec(selected+[a],rest,need_n-1,score+remain[a],{b:remain[b]+int(cost[a,b])for b in rest})
                rec(selected,rest,need_n,score,remain)
            rec([],cells,t,0,{a:0 for a in cells})
            sub[m-t]=best[0]
        nxt={}
        for i,(v,w,old) in table.items():
            for j,(a,b,new)in sub.items():
                choice=v+a,w+b,old+new
                nxt[i+j]=min(nxt.get(i+j,choice),choice)
        table=nxt
    result=[]
    for b,(val,shift,moved)in sorted(table.items()):
        split=np.isin(c,moved);layout=np.where(split,c+100,p)
        need(icost(layout)==val and len(set(layout))==23+b and sum(split)==shift,'budget check')
        result.append(dict(path=label,extra=b,total=23+b,residual_I=val,secondary_from_unsplit=shift,isolated_cell_ids=';'.join(map(str,moved))))
    need(result[-1]['residual_I']==0 and result[0]['residual_I']==icost(p),'endpoints')
    return result

if __name__=='__main__':
    slot_bound()
    base_g,base_c=keep48()[23];aligned=disk('aligned23.csv')
    ag,ac=col(aligned,'parent23'),col(aligned,'cell48')
    need(np.array_equal(ag[I]==ag[J],base_g[I]==base_g[J]),'same 56 edges')
    routes={'direct56':route(base_g,base_c),'align56':route(ag,ac),'pair56':route(ag,ac,True)}
    out=[];states=[dict(id=x)for x in IDS]
    for name,path in routes.items():
        records=write_path(name,path);out.extend(records)
        for k,(p,c)in path.items():
            for i,x in enumerate(states):x[f'{name}_G{k}']=p[i];x[f'{name}_C{k}']=c[i]
        print(name,[(k,records[49-k]['cum_total'],records[49-k]['initial_I'])for k in (48,32,23)],flush=True)
    write('target23_paths.csv',out);write('target23_assignments.csv',states)
    destination={int(r['cell']):int(r['parent']) for r in disk('dest_plan.csv')if r['K']=='23'}
    layouts={'stop23':schedule(destination,23)[23],'edge':merged('edge')[23],'small':merged('small')[23],
             'direct56':routes['direct56'][23],'align56':routes['align56'][23],'free':ref[23],'hub':merged('hub')[23]}
    curves=[]
    for tag,(p,c)in layouts.items():
        data=curve(p,c,tag);curves+=data
        print(tag,[(v['extra'],v['residual_I'],v['secondary_from_unsplit']) for v in data if v['extra']in [0,1,5,10,15,20,24,25,26]],flush=True)
    write('budget23.csv',curves)

