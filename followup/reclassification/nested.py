"""AB fixed parents. Independent per-parent cliques sum to a certified lower bound.
The local colors are explicitly disjoint between parents. Targets are not a path."""
from analyze import Model,here,check,read
import random,sys,csv,io,numpy as np
def search(edges):
 from witness import solve
 import contextlib
 if not edges.any():return {0},[1]*len(edges)
 with contextlib.redirect_stdout(io.StringIO()):return solve(edges,random.Random(431),'single')
def evaluate(generate=False):
 m=Model();ids=m.ids;g=m.score('AB')==2;np.fill_diagonal(g,False)
 pars={k:x for what,k,x in m.layouts() if what=='parent' and k<=48}
 proof=[];report=[];n=len(ids)
 if not generate:
  rows=read(here/'nested_proof.csv')
  check(len(rows)==n and [r['id'] for r in rows]==ids,'ids')
 saved=[[i] for i in ids]
 for k,x in pars.items():
  col=np.zeros(n,int);bits=np.zeros(n,int);lo=hi=0
  for parent in sorted(set(x)):
   idx=np.where(x==parent)[0];e=g[np.ix_(idx,idx)]
   if generate:
    C,color=search(e);col[idx]=np.array(color)+hi
    bits[idx[list(C)]]=1
   else:
    for i in idx:
     label=int(rows[i]['K'+str(k)]);bits[i]=int(label<0);col[i]=abs(label)
   clique=idx[bits[idx]==1]
   check(len(clique)>0 and g[np.ix_(clique,clique)].sum()==len(clique)*(len(clique)-1),'clique '+str(k))
   check(not (e & (col[idx,None]==col[None,idx])).any(),'colors '+str(k))
   lo+=len(clique);hi+=len(set(col[idx]))
  check(min(col)==1 and max(col)==hi and len(set(col))==hi,'nested '+str(k))
  if generate:
   for i in range(n):saved[i].append(int(col[i])*(-1 if bits[i] else 1))
  report.append([k,lo,hi,'impossible' if lo>48 else ('feasible' if hi<=48 else 'open')])
 if generate:
  with (here/'nested_proof.csv').open('x',encoding='utf8',newline='') as f:
   w=csv.writer(f,lineterminator='\n');w.writerow(['id']+['K'+str(k) for k in pars]);w.writerows(saved)
 t=io.StringIO();w=csv.writer(t,lineterminator='\n');w.writerow(['k','lower','upper','fixed_parent_48']);w.writerows(report)
 if generate:(here/'nested.csv').write_text(t.getvalue(),encoding='utf8',newline='\n')
 else:check(t.getvalue()==(here/'nested.csv').read_text(encoding='utf8'),'nested report')
 print('AB fixed parents, gap',sum(a!=b for k,a,b,s in report),'over 48',sum(a>48 for k,a,b,s in report),'under or equal',sum(b<=48 for k,a,b,s in report))
if __name__=='__main__':evaluate('--search' in sys.argv)
