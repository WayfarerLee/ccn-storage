"""Audit the individual and joint graphs from the two independent reconstructions."""
from model import *
import io,hashlib,random,itertools
import networkx as nx

def save(fn,columns,rows,generate):
    a=io.StringIO()
    w=csv.writer(a,lineterminator='\n')
    w.writerow(columns);w.writerows(rows)
    p=HERE/fn
    if generate:
        with p.open('x',encoding='utf8',newline='') as f:f.write(a.getvalue())
    else:
        check(p.read_text(encoding='utf-8')==a.getvalue(),'mismatch in '+fn)

def valid(d,C,x):
    q=len(C)
    check(len(x)==len(d) and len(set(C))==q>0 and set(x)==set(range(1,q+1)),'labels or clique')
    check((d[np.ix_(C,C)]==2).sum()==q*(q-1),'clique')
    check(tally(d,x)[0]==0,'conflicting color')
    return q

def alkali(m,name,d):
    # Off-card stress: ADD the possibility of 33;10;100 for the NaHS solution.
    # This supplements, never replaces, the official 33;61;100.
    if name in ('Mix','Cards'):
        op={i:set.union(set(),*v) for i,v in options(m,name=='Cards').items()}
    else:
        which={'Duo':['M0'],'Consensus':['M0','AB'],'Legacy':['M0'],'Review':list(m.scenarios)}[name]
        op={j:set.union(set(),*(m.scenarios[t][j] for t in which)) for j in m.ids}
        if name=='Legacy':
            for r in read(ROOT/'data/alternative_groups.csv'):op[r['id']].update(nums(r['alternative_groups']))
    op[G]={5,76,100}
    pairs=build();h=d.copy();i=m.index[S]
    for j,mid in enumerate(m.ids):
        if j!=i:h[i,j]=h[j,i]=max(h[i,j],max(pairs[10,z] for z in op[mid]))
    return h

def fixed_merges(d,colors,q):
    # A matching of pairs of color classes joined by just one edge.
    # Disjoint merges consume one independent label and leave one conflict each.
    labels=np.eye(q,dtype=np.int64)[colors-1]
    cost=labels.T@(d==2).astype(np.int64)@labels
    graph=nx.from_numpy_array(cost==1)
    return sorted(tuple(sorted((u+1,v+1))) for u,v in nx.max_weight_matching(graph,maxcardinality=True))

def main(generate=False,deep=False):
    m=Model()
    if generate or deep:
        from independent import evaluate
        other=evaluate(ROOT,True)
        witnesses=other.pop('witnesses')
        check(other.pop('vertex_order')==m.ids,'order')
        if generate:
            for fn,data in [('crosscheck.json',other),('cases_proof.json',witnesses)]:
                with (HERE/fn).open('x',encoding='utf8',newline='') as f:
                    json.dump(data,f,indent=1,ensure_ascii=False);f.write('\n')
        else:check(json.loads(json.dumps(other))==json.loads((HERE/'crosscheck.json').read_text(encoding='utf8')),'independent replay')
    book=json.loads((HERE/'crosscheck.json').read_text(encoding='utf8'))
    cert=json.loads((HERE/'cases_proof.json').read_text(encoding='utf8'))
    def audit(d,record):
        raw=d[m.ii,m.jj].tobytes()
        key=hashlib.sha256(raw).hexdigest()
        check(record['sha256']==key and (record['I'],record['C'],record['O'])==(raw.count(2),raw.count(1),raw.count(0)),'matrix')
        a=cert[key]
        q=valid(d,[m.index[i] for i in a['clique']],np.array(a['colors']))
        check(q==record['upper']==record['lower'],'mismatched bounds')
        return q
    scenarios=[];aggregate={}
    lookup={(r['background'],r[G],r[S]):r for r in book['cases']}
    check(len(lookup)==len(book['cases'])==128,'case count')
    for bg,a,b,d in scenario_grid(m):
        tags=bg,code(forms(5,76)[a]),code(forms(33,61)[b])
        r=lookup[tags];q=audit(d,r)
        scenarios.append([*tags,r['I'],r['C'],q,r['sha256']])
        if bg not in aggregate:aggregate[bg]=d
        else:aggregate[bg]=np.maximum(aggregate[bg],d)
    save('cases.csv',['background',G,S,'I','C','minimum','sha256'],scenarios,generate)
    scope_rows=[];stress=[];anchors={}
    if not generate:
        saved=read(HERE/'proof.csv')
        check([r['id'] for r in saved]==m.ids,'robust certificates')
    for scope,d in envelopes(m):
        if scope in ('Duo','Consensus','Review'):
            keys={'Duo':['M0'],'Consensus':['M0','AB'],'Review':list(m.scenarios)}[scope]
            check(np.array_equal(d,np.maximum.reduce([aggregate[t] for t in keys])),'form cover')
        r=book['scopes'][scope]
        q=audit(d,r)
        h=alkali(m,scope,d)
        if generate:
            from witness import solve
            cl,cols=solve(h==2,random.Random(248),scope)
            v=np.array([-x if j in cl else x for j,x in enumerate(cols)])
        else:v=np.array([int(row[scope]) for row in saved])
        anchors[scope]=v
        x=abs(v);cl=list(np.flatnonzero(v<0))
        check(valid(d,cl,x)==valid(h,cl,x)==q,'unchanged minimum in additional stress')
        stress.append([scope,*tally(h),tally(h)[0]-r['I'],q,*tally(h,x)])
        scope_rows.append([scope,r.get('nominal',r.get('combinations')),r['I'],r['C'],q,*tally(d,x)])
        if generate:
            pairs=fixed_merges(d,x,q)
            print('single-edge merges',scope,len(pairs),flush=True)
        print('PASS',scope,q,flush=True)
    save('proof.csv',['id',*anchors],[[i]+[v[j] for v in anchors.values()] for j,i in enumerate(m.ids)],generate)
    save('summary.csv',['scope','cases','I','C','minimum','inside_I','inside_C'],scope_rows,generate)
    save('alkali.csv',['scope','I','C','new_I','minimum','inside_I','inside_C'],stress,generate)
    print('PASS 128 conditions, six unions, six additional stress tests')
if __name__=='__main__':main('--search' in sys.argv,'--deep' in sys.argv)
