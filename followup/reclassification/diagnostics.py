"""Post-comparison diagnostics. No optimality claim about rescored allocations."""
from analyze import *
import itertools
def save(export,path,title,rows):
 t=io.StringIO();w=csv.writer(t,lineterminator='\n');w.writerow(title.split());w.writerows(rows);p=here/(path+'.csv')
 if export:p.write_text(t.getvalue(),encoding='utf8',newline='\n')
 else:check(p.read_text(encoding='utf8')==t.getvalue(),path)
 print('PASS',path,len(rows))
def main(export):
 m=Model()
 tab=build();n=len(m.ids);idx=m.ii,m.jj
 orig=m.scenarios['M0'];ab=m.scenarios['AB']
 alloc={k:x for what,k,x in m.layouts() if what=='free'}
 ref={(int(r['k']),int(r['a']),int(r['b'])) for r in dat('certificates/rg48_events.csv')}
 check(len(ref)==1300,'prior event count')
 events=[];data=[];d0=m.score('M0')[idx];k48=next(arr for kind,k,arr in m.layouts() if kind=='base48');fixed=(k48[m.ii]==k48[m.jj])
 for name in ['M0','AB','A','B']:
  sc=m.scenarios[name];gs=[sc[i] for i in m.ids];allowed=m.score(name)[idx]==2
  active=defaultdict(list)
  for u in np.where(allowed)[0]:
   for a,b in {tuple(sorted((a,b))) for a in gs[m.ii[u]] for b in gs[m.jj[u]] if tab[a,b]==2}:active[a,b].append(u)
  present=set()
  for (a,b),ind in sorted(active.items()):
   i,j=m.ii[ind],m.jj[ind];before=len(ind)
   for k in range(2,50):
    now=int(np.sum(alloc[k][i]==alloc[k][j]))
    if now>before:present.add((k,a,b))
    before=now
  if name=='M0':check(present==ref,'free fixed-layout events')
  events.append([name,len(active),len(present),len(ref&present),len(ref-present),len(present-ref)])
 save(export,'fixed_events','scenario active_rg_pairs decreases common lost added',events);print(events)
 for subset in [set(x) for k in range(1,4) for x in combinations([13,28,76],k)]:
  sc={i:(orig[i]-subset)|(ab[i]&subset) for i in m.ids}
  changed=[i for i,id_ in enumerate(m.ids) if sc[id_]!=orig[id_]]
  new=m.score('M0')
  for i in changed:
   for j,id_ in enumerate(m.ids):
    new[i,j]=new[j,i]=max(tab[a,b] for a in sc[m.ids[i]] for b in sc[id_])
  ds=new[idx]
  if len(subset)==3:check(sc==ab,'other differences')
  data.append([code(subset),len(changed),int((ds!=d0).sum()),int(((ds==2)&(d0!=2)).sum()),int(((ds!=2)&(d0==2)).sum()),int((fixed&(ds==2)).sum())])
 save(export,'ablation','groups changed_ids changed_pairs new_I lost_I base48_I',data);print(data)
 by=[]
 for label in ['A','B']:
  sc=m.scenarios[label]
  for i in m.ids:
   if sc[i]==ab[i]:continue
   base=m.score('AB');k=m.index[i]
   v=m.charges[m.values[label][k],m.values['AB']]
   z=base[k,:].copy();z[k]=v[k]
   by.append([label,i,code(ab[i]),code(sc[i]),int(sum((z!=2)&(v==2))),int(sum((z==2)&(v!=2)))])
 save(export,'disagreement','rater id AB_groups candidate new_I lost_I',by)
if __name__=='__main__':main('--export' in sys.argv)
