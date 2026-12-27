"""No optimiser. Enumerate every potentially improving terminal label set and relax the first step."""
from model import *
v=base49
sizes=Counter(map(int,v));order=sorted(sizes,key=lambda j:(-sizes[j],j))
blocks={j:set(map(int,np.where(v==j)[0]))for j in order}
cost=np.stack([E[:,v==j].sum(1)for j in range(50)],axis=1)
sums=[sum(sizes[g]for g in order[:k])for k in range(50)]
def candidates(k,budget):
    def go(i,sel,retained):
        need_n=k-len(sel)
        if need_n==0:
            yield set(sel);return
        for j in range(i,50-need_n):
            if retained+sums[j+need_n]-sums[j]<sums[k]-budget:break
            yield from go(j+1,sel+[order[j]],retained+sizes[order[j]])
    yield from go(0,[],0)
def prove(k):
    lb0=N-sums[k]
    witness=2+sum(sorted(S.values())[:48-k])
    margin=witness-lb0-1
    need(margin in [0,1],k)
    if k>=33:
        # Hitting the counting bound leaves only singleton losses, all transfers
        # must enter an untouched permanent label. At step one this would be a direct merge.
        need(margin==0 and sum(z==1 for z in sizes.values())>=49-k,'singleton loss')
        need(all(cost[x,h]>0 for g,b in blocks.items() if len(b)==1 for x in b for h in order if h!=g),'merge')
        return dict(K=k,plain_lb=lb0,upper=witness,lb=witness,slack_excluded=margin,sets='all_with_singleton_loss',closures='',survivors=0)
    seen=pairs=0
    for R in candidates(k,margin):
        seen+=1
        spare=margin-(sums[k]-sum(sizes[g]for g in R))
        need(spare in [0,1],k)
        outside=set(order)-R
        # H contains records blocked in every surviving group by at least one original resident.
        hard=set(np.where((cost[:,list(R)]>0).all(1))[0])
        for g in outside:
            pairs+=1
            stuck=hard&blocks[g]
            # Lower bound + 0: departure to a permanent group only; no survivor may move.
            need(stuck,(k,R,g,'free placement not excluded'))
            if not spare:continue
            # Lower bound + 1: the only paid change is outside -> outside. The old
            # hard records of that destination have to stay there at this step.
            if len(stuck)==1:
                x=next(iter(stuck))
                for h in outside-{g}:
                    need(any(E[x,j]for j in blocks[h]&hard),(k,g,h,'lateral'))
            # Or one R resident moves to another R. All blocked items must now fit
            # in the single modified origin group. Its removed resident needs a destination.
            for a in R:
                if any(cost[x,a]!=1 for x in stuck):continue
                for t in blocks[a]:
                    if all(E[x,t]for x in stuck):
                        need(all(cost[t,h]>0 for h in R-{a}),(k,g,a,t,'survivor export'))
    need(seen>0,k)
    return dict(K=k,plain_lb=lb0,upper=witness,lb=witness,slack_excluded=margin,sets=seen,closures=pairs,survivors=0)
if __name__=='__main__':
    rows=[prove(k)for k in range(48,0,-1)]
    write('movement_bounds.csv',rows)
    print('PASS 48 lower bounds, based on initial K49, at most 48 total final cells from K48, 0 final incompatible edges.')
    print('Candidate terminal sets K=1..32',sum(int(v['sets'])for v in rows[16:]),'closure pairs',sum(int(v['closures'])for v in rows[16:]))
    print('Upper numbers also require actual paths: run paths.py and check_paths.py.')

