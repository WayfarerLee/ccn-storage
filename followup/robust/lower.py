"""Independent lower bound for movement at the chromatic number.
For each old label and each final clique color, bound how many vertices can
remain by an exact maximum independent set on that label. Each old label
uses a different color. This matching relaxation can only overstate retention.
"""
from model import *
from results import alkali,save,valid
from functools import lru_cache
from scipy.optimize import linear_sum_assignment

def infer(d,anchor):
    # A clique of size q uses every label. A singleton domain forces equality;
    # disjoint domains prohibit equality. Only valid for exactly q labels.
    z=d==2
    while True:
        allowed=(~z[:,anchor]).astype(np.int32)
        check(np.all(allowed.sum(1)>0),'empty domain')
        delta=(allowed@allowed.T)==0
        for i in np.flatnonzero(allowed.sum(1)==1):
            delta[:,anchor[allowed[i].argmax()]]|=z[:,i]
        w=z|delta|delta.T
        check(not w.diagonal().any(),'contradiction')
        if np.array_equal(z,w):return z
        z=w


def retain(x,h,cl):
    # Capacity of one old label conditional on mapping to each clique color.
    adj=[frozenset(np.flatnonzero(h[i]&(x==x[i])).tolist()) for i in range(len(x))]
    @lru_cache(None)
    def beta(segment):
        if not segment:return 0
        v=max(segment,key=lambda a:len(adj[a]&segment))
        pos=adj[v]&segment
        if not pos:return len(segment)
        return max(beta(segment-{v}),1+beta(segment-{v}-pos))
    t=np.array([[beta(frozenset(np.flatnonzero((x==label)&~h[v]).tolist())) for v in cl]
                for label in range(1,int(max(x))+1)])
    a,b=linear_sum_assignment(t,maximize=True)
    check(len(a)==max(x) and len(set(b))==len(b),'injective mapping')
    return int(t[a,b].sum())

def verify(generate=False):
    m=Model(); proof=read(HERE/'proof.csv')
    costs={(r['scope'],r['condition'],int(r['start'])):int(r['moves']) for r in read(HERE/'relocation.csv')}
    table=[];tested=set()
    for scope,matrix0 in envelopes(m):
        y=np.array([int(r[scope]) for r in proof])
        cl=list(np.flatnonzero(y<0))
        for grade,d in [('union',matrix0),('alkali',alkali(m,scope,matrix0))]:
            valid(d,cl,abs(y))
            h=infer(d,cl)
            for k,x in starts(m).items():
                base=len(x)-retain(x,h,cl)
                target=costs[scope,grade,k]
                if scope in ('Review','Mix'):
                    # Exhaust all possible colors for T0822. Its neighbors
                    # cannot stay on the corresponding anchor's final label.
                    v=m.index['T0822']
                    values=[]
                    for a in cl:
                        if h[v,a]:continue
                        z=h.copy();z[a]|=h[v];z[:,a]=z[a]
                        cost=len(x)-retain(x,z,cl)
                        values.append(cost)
                        table.append([scope,grade,k,base,m.ids[v],m.ids[a],cost,target])
                    check(values and min(values)==target,'branch bound')
                else:
                    check(base==target,'matching bound')
                    table.append([scope,grade,k,base,'','',base,target])
                tested.add((scope,grade,k))
    check(tested==set(costs) and len(tested)==24,'scope coverage')
    save('movement_bounds.csv','scope condition start basic_bound split anchor branch_bound achieved'.split(),table,generate)
    print('PASS all 24 relocation lower bounds by injective matching, independent of CP-SAT')
if __name__=='__main__':verify('--search' in sys.argv)
