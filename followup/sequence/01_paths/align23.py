"""Keep the 56 incompatible pairs of the 23-group certificate. Fit the other records to its retained cells.
Find a new 48-colouring closer to the fixed start. Only the achieved movement counts are used as bounds."""
from model import *
from paths import keep48,write_path,terminal,order
from scipy.optimize import Bounds,LinearConstraint,milp
from scipy.sparse import coo_matrix
g,c=keep48()[23]
old=base49
fixed=(E&(g[:,None]==g)).any(1)
clique=json.loads(Z.read(NAME+'/certificates/minimum_groups.json'))[0]['clique']
fixed[[IDS.index(i)for i in clique]]=True
parents=sorted(set(g))
main={h:max(Counter(c[g==h]),key=Counter(c[g==h]).get) for h in parents}
anchor=sorted(set(c))
choices={i:parents for i in np.flatnonzero(~fixed)}
while True:
    choices={i:[h for h in allowed if not E[i,fixed&(g==h)].any()]for i,allowed in choices.items()}
    force=[i for i,opts in choices.items()if len(opts)==1]
    if not force:break
    for i in force:
        need(g[i]==choices[i][0],'forced')
        fixed[i]=True;del choices[i]
by=defaultdict(list)
for i in choices:by[old[i],E[i].tobytes()].append(i)
classes=list(by.values())
obj=[];integer=[];index={};eq=[];rhs=[];lo=[]
def var(key,cost=0,binary=1):
    if key not in index:
        index[key]=len(obj);obj.append(cost);integer.append(binary)
    return index[key]
def row(coeff,limit=1,bottom=-np.inf):
    eq.append(coeff);rhs.append(limit);lo.append(bottom)
# Assignment of each class to a single retained cell. No new conflict may be added.
for j,b in enumerate(classes):
    row({var(('x',j,h)):1 for h in choices[b[0]]},1,1)
for i,b in enumerate(classes):
    for j,a in enumerate(classes[:i]):
        if E[b[0],a[0]]:
            for h in set(choices[b[0]])&set(choices[a[0]]):
                row({var(('x',i,h)):1,var(('x',j,h)):1})
# One-to-one matching of the start labels to the 48 individual cells.
pinned=Counter(zip(old[fixed],c[fixed]))
for h,a in pinned:var(('y',h,a),-pinned[h,a])
for i,b in enumerate(classes):
    for h in choices[b[0]]:
        ix=var(('x',i,h));iy=var(('y',old[b[0]],main[h]))
        iz=var(('z',i,h),-len(b),0)
        row({iz:1,ix:-1},0);row({iz:1,iy:-1},0)
for pos in (1,2):
    for a in sorted(set(k[pos]for k in index if k[0]=='y')):
        row({j:1 for k,j in index.items()if k[0]=='y' and k[pos]==a})
r,v,val=zip(*[(r,j,weight)for r,coeff in enumerate(eq)for j,weight in coeff.items()])
mat=coo_matrix((val,(r,v)),shape=(len(eq),len(obj))).tocsc()
print('fixed',int(fixed.sum()),'classes',len(classes),'variables',len(obj),'constraints',len(eq),flush=True)
sol=milp(obj,integrality=integer,bounds=Bounds(0,1),constraints=LinearConstraint(mat,lo,rhs),options={'mip_rel_gap':0,'time_limit':80})
need(sol.x is not None,'no solution')
print('restricted solver',sol.message,sol.fun,'bound',sol.mip_dual_bound,flush=True)
gg=g.copy();cc=c.copy()
for j,b in enumerate(classes):
    sel=[h for h in choices[b[0]]if sol.x[index['x',j,h]]>.5]
    need(len(sel)==1,'class')
    gg[b]=sel[0];cc[b]=main[sel[0]]
check(23,gg,cc)
need(np.array_equal(gg[I]==gg[J],g[I]==g[J]) and icost(gg)==56,'same pairs')
assignment=[dict(id=x,parent23=gg[i],cell48=cc[i],pinned=int(fixed[i]))for i,x in enumerate(IDS)]
write('aligned23.csv',assignment)
print('PASS start -> cells',N-matched(base49,cc)[0], 'cells -> final',N-sum(max(Counter(cc[gg==a]).values())for a in parents),'final I 0')

