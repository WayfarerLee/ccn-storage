"""Search helper. Only the saved cliques and colorings enter the proof checker."""
import csv,random,sys
import numpy as np
from pathlib import Path
from analyze import Model,here,root,check
def bits(j):
 while j:
  l=j&-j;yield l.bit_length()-1;j^=l
def solve(graph,rng,primary):
 np.fill_diagonal(graph,False)
 rows,select,inv=np.unique(graph,axis=0,return_inverse=True,return_index=True);inv=inv.reshape(-1)
 edges=rows[:,select];n=len(edges)
 assert np.array_equal(edges[inv,:][:,inv],graph)
 adj=[tuple(map(int,np.flatnonzero(v))) for v in edges]
 deg=list(map(len,adj));mask=[sum(1<<i for i in a) for a in adj];U=(1<<n)-1
 clique=[]
 for it in range(360):
  a=U;chosen=[]
  if it and it<=n:
   a=mask[it-1];chosen=[it-1]
  while a:
   v=max(bits(a),key=lambda i:(mask[i]&a).bit_count()+rng.random()*(1 if it<=n else 4))
   a&=mask[v];chosen.append(v)
  if len(chosen)>len(clique):clique=chosen
 def dsat(cl,noise):
  col=[0]*n;left=U;used=[0]*n
  for p in range(n):
   v=cl[p] if p<len(cl) else max(bits(left),key=lambda i:(used[i].bit_count(),(mask[i]&left).bit_count()+noise*rng.random()))
   avail=(~used[v])&U;t=avail&-avail
   if p>=len(cl) and noise>1 and t.bit_length()<len(clique) and rng.random()<.5:
    choices=avail&((1<<len(clique))-1)
    if choices:t=1<<rng.choice(list(bits(choices)))
   col[v]=t.bit_length();left^=1<<v
   for w in adj[v]:used[w]|=t
  return col
 best=dsat(clique,0)
 for i in range(150):
  if max(best)==len(clique):break
  cc=clique.copy();rng.shuffle(cc);c=dsat(cc if i%4 else [],i%13+1)
  if max(c)<max(best):best=c
 def exact(k,budget):
  co=[0]*n;used=[0]*n;nodes=[0];allc=(1<<k)-1
  def go(left,top):
   nodes[0]+=1
   if nodes[0]>budget:return False
   if not left:return True
   v=max(bits(left),key=lambda i:(used[i].bit_count(),(mask[i]&left).bit_count(),deg[i]))
   opts=allc&~used[v]&((1<<(top+1))-1)
   while opts:
    opt=opts&-opts;opts^=opt
    upd=[];ok=True;co[v]=opt.bit_length()
    for w in bits(left&mask[v]):
     if used[w]&opt:continue
     upd.append(w);used[w]|=opt
     if used[w]==allc:ok=False;break
    if ok and go(left^(1<<v),max(top,co[v])):return True
    for w in upd:used[w]^=opt
    co[v]=0
    if nodes[0]>budget:break
   return False
  left=U
  for j,v in enumerate(clique):
   co[v]=j+1;left^=1<<v
   for w in adj[v]:used[w]|=1<<j
  return co if go(left,len(clique)) else None
 if max(best)>len(clique):
  for k in range(len(clique),max(best)):
   col=exact(k,200000)
   if col:best=col;break
 print(primary,n,len(clique),max(best),flush=True)
 return {select[v] for v in clique},[best[i] for i in inv]
def main():
 m=Model();out=[];cache={}
 for idx,name in enumerate(m.scenarios):
  graph=m.score(name)==2
  raw=np.packbits(graph).tobytes()
  if raw not in cache:cache[raw]=solve(graph,random.Random(3819+idx),name)
  cl,co=cache[raw]
  for i,mid in enumerate(m.ids):out.append([name,mid,int(i in cl),co[i]])
 with Path(sys.argv[1]).open('x',newline='',encoding='utf8') as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(['scenario','id','clique','color']);w.writerows(out)
if __name__=='__main__':main()
