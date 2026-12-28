"""Lexicographic objective: use q=chromatic number, then minimize changed labels.
A lower-bound replay rejects the existence of ANY placement with one fewer move.
It does not require the search to reproduce one particular optimal placement.
"""
from results import *
from scipy.optimize import linear_sum_assignment

def optimize(d,x,cl,cut=None,full=False):
    from ortools.sat.python import cp_model as cp
    q=len(cl); k=int(max(x))
    h=d==2
    # Nonadjacent vertices with identical open neighborhoods AND old label
    # can choose one shared destination in some optimum. If one stays, keep
    # them all. Otherwise choose any of their destination labels. A q-clique
    # prevents loss of a label. --full leaves all 767 records uncompressed.
    twins={}
    for i,g in enumerate(x):
        twins.setdefault(i if full else (g,h[i].tobytes()),[]).append(i)
    z=cp.CpModel()
    old={j:z.new_int_var(0,q-1,'old'+str(j)) for j in range(1,k+1)}
    z.add_all_different(list(old.values()))
    # Label each final group by its unique clique member. This removes the
    # final permutation symmetry, not the choice of which old groups stay.
    opt={};col={};diff={};terms=[]
    for members in twins.values():
        i=members[0]
        opt[i]=set(np.flatnonzero(~h[i,cl]).tolist())
        col[i]=z.new_int_var_from_domain(cp.Domain.from_values(sorted(opt[i])),'v'+str(i))
        diff[i]=z.new_bool_var('change'+str(i))
        z.add(col[i]==old[x[i]]).only_enforce_if(~diff[i])
        z.add(col[i]!=old[x[i]]).only_enforce_if(diff[i])
        terms.append(len(members)*diff[i])
    for i,j in itertools.combinations(col,2):
        if h[i,j]:
            if opt[i]&opt[j]:z.add(col[i]!=col[j])
            if x[i]==x[j]:z.add_bool_or([diff[i],diff[j]])
    if cut is None:z.minimize(sum(terms))
    else:z.add(sum(terms)<=cut)
    s=cp.CpSolver()
    s.parameters.num_workers=4
    s.parameters.random_seed=47
    result=s.solve(z)
    if cut is not None:
        check(result==cp.INFEASIBLE,('lower bound not proved',cut,s.status_name(result)))
        return
    check(result==cp.OPTIMAL and round(s.objective_value)==round(s.best_objective_bound),'not optimal')
    labels={s.value(a):j for j,a in old.items()}
    for j in range(q):
        if j not in labels:labels[j]=len(labels)+1
    y=x.copy()
    for members in twins.values():y[members]=labels[s.value(col[members[0]])]
    check(np.sum(x!=y)==s.objective_value,'movement')
    return y

def distance(x,y):
    a=np.zeros((max(x),max(y)),np.int64)
    np.add.at(a,(x-1,y-1),1)
    return len(x)-a[linear_sum_assignment(a,maximize=True)].sum()

def run(generate=False,prove=False,full=False):
    m=Model();proof=read(HERE/'proof.csv')
    original=starts(m)
    rows=[];changes=[];vectors={}
    if not generate:
        saved=read(HERE/'updated.csv')
        check([r['id'] for r in saved]==m.ids,'starting records')
    for name,matrix0 in envelopes(m):
        anchor=[i for i,r in enumerate(proof) if int(r[name])<0]
        stress=alkali(m,name,matrix0)
        for grade,d in [('union',matrix0),('alkali',stress)]:
            for k,x in original.items():
                key=f'{name}_{grade}_{k}'
                if generate:y=optimize(d,x,anchor)
                else:y=np.array([int(r[key]) for r in saved])
                q=valid(d,anchor,y)
                cost=int(np.sum(x!=y))
                check(distance(x,y)==cost,'label alignment')
                if prove:optimize(d,x,anchor,cost-1,full)
                vectors[key]=y
                changes.extend([name,grade,k,m.ids[i],x[i],y[i]] for i in np.flatnonzero(x!=y))
                rows.append([name,grade,k,q,*tally(d,x),cost,*tally(d,y)])
                print(name,grade,k,q,cost,'optimal' if generate or prove else 'witness',flush=True)
    save('updated.csv',['id',*vectors],[[mid]+[y[i] for y in vectors.values()] for i,mid in enumerate(m.ids)],generate)
    save('changes.csv','scope condition start id before after'.split(),changes,generate)
    save('relocation.csv','scope condition start final before_I before_C moves after_I after_C'.split(),rows,generate)

if __name__=='__main__':
    run('--search' in sys.argv,'--prove' in sys.argv or '--full' in sys.argv,'--full' in sys.argv)
