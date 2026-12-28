"""Overlay whole external NOAA profiles, not the single-group switches in factors.py."""
from analyze import *
from diagnostics import save
def main(export=False):
 import random
 m=Model();cards={r['url'].split('/')[-1]:nums(r['groups']) for r in read(here/'cards.csv')}
 check(cards['8707']=={5,76,100} and cards['7784']=={33,61} and cards['4498']=={33,61,100},'card profiles')
 targets=['T0599','T0749'];n=len(m.ids);book=build()
 if not export:
  saved=read(here/'forms_proof.csv')
  check(len(saved)==n and [r['id'] for r in saved]==m.ids,'structure')
 keys=[];rows=[];proof=[[x] for x in m.ids]
 for scenario in ['M0','AB']:
  for a in ['base','8707']:
   for b in ['base','7784','4498']:
    key='_'.join([scenario,a,b]);keys.append(key)
    sc=m.scenarios[scenario].copy()
    d=m.score(scenario)
    for label,z in zip(targets,[a,b]):
     if z=='base':continue
     sc[label]=cards[z];i=m.index[label]
     for j,other in enumerate(m.ids):
      d[i,j]=d[j,i]=max(book[g,h] for g in sc[label] for h in sc[other])
    e=d==2;np.fill_diagonal(e,False)
    if export:
     from witness import solve
     C,cols=solve(e.copy(),random.Random(36),key)
     x=np.array([-v if j in C else v for j,v in enumerate(cols)])
    else:x=np.array([int(r[key]) for r in saved])
    y=abs(x);z=x<0;size=int(z.sum())
    check(int(e[z,:][:,z].sum())==size*(size-1),'bad clique')
    check(not (e&(y[:,None]==y[None,:])).any() and len(set(y))==size and min(y)==1,'bad colors')
    for r,t in zip(proof,x):r.append(t)
    rows.append([scenario,a,b,int(e.sum())//2,int((d[m.ii,m.jj]==1).sum()),size])
 save(export,'forms_proof','id '+' '.join(keys),proof)
 save(export,'forms','background T0599 T0749 I C minimum',rows)
if __name__=='__main__':main('--search' in sys.argv)
