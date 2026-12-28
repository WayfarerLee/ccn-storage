"""Certificate for a minimum number of changed records after relabeling.
Fix each starting allocation separately. No cost is assumed for assigning new names."""
from analyze import *
def work(export):
 import networkx as nx
 m=Model();gs=[m.score(c)==2 for c in ['M0','AB']]
 union=gs[0]|gs[1];np.fill_diagonal(union,False)
 for g in gs:np.fill_diagonal(g,False)
 repairs=[];rows=[]
 for typ,k,x in m.layouts():
  if (typ,k) not in [('base48',48),('parent',49),('parent',48)]:continue
  equal=x[:,None]==x[None,:];bad=gs[1]&equal
  scenario=typ+'_'+str(k)
  if export:
   mat=nx.from_numpy_array(bad)
   matching=nx.max_weight_matching(mat,maxcardinality=True)
   lower=len(matching)
   endpoints={}
   for u,v in matching:endpoints[u]=v;endpoints[v]=u
   cover=set()
   for comp in nx.connected_components(mat):
    if len(comp)==1:continue
    cut=nx.bipartite.color(mat.subgraph(comp))
    p,q=({i for i in comp if cut[i]==side} for side in [0,1])
    if (len(q),sum(not any(not union[i,x==j].any() for j in set(x)) for i in q))<(len(p),sum(not any(not union[i,x==j].any() for j in set(x)) for i in p)):p=q
    cover.update(p)
   check(len(cover)==lower,'cover size')
   y=x.copy();y[list(cover)]=-1
   def place(left):
    if not left:return len(set(y))==k
    dest={i:[j for j in sorted(set(x)) if j!=x[i] and not union[i,y==j].any()] for i in left}
    i=min(left,key=lambda i:(len(dest[i]),i))
    for j in dest[i]:
     y[i]=j
     if place(left-{i}):return True
     y[i]=-1
    return False
   check(place(cover),'could not place')
   for i in sorted(cover):rows.append([scenario,m.ids[i],x[i],y[i],m.ids[endpoints[i]]])
  else:
   y=x.copy();seen=set()
   for r in read(here/'repair.csv'):
    if r['start']!=scenario:continue
    i=m.index[r['id']];j=m.index[r['paired_id']]
    check(i!=j and i not in seen and j not in seen and bad[i,j],'not disjoint conflicts')
    check(x[i]==int(r['from']) and x[i]!=int(r['to']),'movement')
    seen.update([i,j]);y[i]=int(r['to'])
   lower=len(seen)//2
  check(set(y)==set(x) and sum(x!=y)==lower,'groups or cost')
  check(not (union&(y[:,None]==y[None,:])).any(),'not valid under both')
  c=m.score('AB')[m.ii,m.jj]==1
  repairs.append([scenario,k,int(bad.sum())//2,lower,int(sum(x!=y)),int(sum(c&(x[m.ii]==x[m.jj]))),int(sum(c&(y[m.ii]==y[m.jj])))])
 if export:
  with (here/'repair.csv').open('x',encoding='utf8',newline='') as f:
   w=csv.writer(f,lineterminator='\n');w.writerow(['start','id','from','to','paired_id']);w.writerows(rows)
 else:check(len(read(here/'repair.csv'))==sum(v[3] for v in repairs),'extra rows')
 t=io.StringIO();w=csv.writer(t,lineterminator='\n');w.writerow(['start','k','fixed_I','lower','achieved','before_C','after_C']);w.writerows(repairs)
 if export:(here/'repair_summary.csv').write_text(t.getvalue(),encoding='utf8',newline='\n')
 else:check((here/'repair_summary.csv').read_text(encoding='utf8')==t.getvalue(),'summary')
 print(t.getvalue())
if __name__=='__main__':work('--search' in sys.argv)
