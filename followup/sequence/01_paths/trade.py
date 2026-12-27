"""K23 sensitivity: move only non-incident records. No new incompatible pair may be formed.
Kept cells have the same terminal parents. Searches are witnesses, not optimality claims."""
from model import *
from paths import keep48,write_path
from target23 import route,disk
orig=disk('aligned23.csv')
AG,AC=col(orig,'parent23'),col(orig,'cell48')
G0,C0=keep48()[23]
lock=col(orig,'pinned')>0
group=np.zeros(49,dtype=int)
for x in range(1,49):
    group[x]=int(AG[np.flatnonzero(AC==x)[0]])
main=[int(max(Counter(AC[AG==h]),key=Counter(AC[AG==h]).get))for h in sorted(set(AG))]
chosen=np.array(main,dtype=int)
def search(g,c,price,seed):
    # Bounded coordinate descent with a fixed one-to-one label match per sweep.
    g=g.copy();c=c.copy();rng=np.random.default_rng(seed)
    big=np.zeros((N,24),np.int32);fine=np.zeros((N,49),np.int32)
    for x in range(1,24):big[:,x]=E[:,g==x].sum(1)
    for x in range(1,49):fine[:,x]=C[:,c==x].sum(1)
    for _ in range(35):
        ov,labels=matched(base49,c)
        old=np.array([0]+[labels[x]for x in range(1,49)])
        count=0
        for i in rng.permutation(np.flatnonzero(~lock)):
            x=c[i]
            options=chosen[big[i,group[chosen]]==0]
            score=fine[i,options]-price*(old[options]==base49[i])
            best=int(np.argmin(score));y=options[best]
            if score[best]>=fine[i,x]-price*int(old[x]==base49[i]):continue
            big[:,g[i]]-=E[:,i];big[:,group[y]]+=E[:,i]
            fine[:,x]-=C[:,i];fine[:,y]+=C[:,i]
            c[i]=y;g[i]=group[y];count+=1
        if not count:break
    need(np.array_equal(g[I]==g[J],AG[I]==AG[J]),'I')
    check(23,g,c)
    m=N-matched(base49,c)[0]+N-sum(max(Counter(c[g==h]).values()) for h in set(g))
    return m,ccost(c),g,c
if __name__=='__main__':
    solutions={}
    for source,gg,cc in [('adapted',AG,AC),('published',G0,C0)]:
        for price in [0,1,2,4,6,8,10,12,16,20,24,30,38,46,55,70,100,150,1000]:
            for seed in range(3):
                m,a,g,c=search(gg,cc,price,seed)
                key=(m,a)
                if key not in solutions or ccost(g)<solutions[key][0]:
                    solutions[key]=(ccost(g),source,price,seed,g,c)
    frontier=[];data=[dict(id=x)for x in IDS]
    best=10**9
    for (m,a),(cg,source,price,seed,g,c) in sorted(solutions.items()):
        if a>=best:continue
        best=a
        tag='v'+str(len(frontier)+1)
        frontier.append(dict(option=tag,cum_moves=m,initial_I=56,initial_C=cg,final_I=0,final_C=a,source=source,price=price,seed=seed))
        for i,row in enumerate(data):row[tag+'_G']=g[i];row[tag+'_C']=c[i]
    write('trade23.csv',frontier);write('trade23_labels.csv',data)
    i0=min((x for x in frontier if x['final_C']<=ccost(C0)),key=lambda x:x['cum_moves'])
    selected=[frontier[0],i0,frontier[-1]]
    rows=[];states=[dict(id=x)for x in IDS]
    for label,u in zip(['low_move','no_more_C','low_C'],selected):
        tag=u['option'];g=col(data,tag+'_G');c=col(data,tag+'_C')
        rs=route(g,c);out=write_path(label,rs)
        need(out[-1]['cum_total']==u['cum_moves'] and out[-1]['final_C']==u['final_C'],'objective')
        rows+=out
        for k,(p,c)in rs.items():
            for i,row in enumerate(states):row[label+'_G'+str(k)]=p[i];row[label+'_C'+str(k)]=c[i]
        print(label,u,flush=True)
    write('trade23_paths.csv',rows);write('trade23_assignments.csv',states)
    print('PASS candidates',len(solutions),'nondominated within search',len(frontier))

