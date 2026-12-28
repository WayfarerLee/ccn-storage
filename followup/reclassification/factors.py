"""Post hoc, two disputed assignments, held apart from any change in physical form."""
from analyze import *
from diagnostics import save
def main(export=False):
 m=Model();a=m.values['A'];rows=[];proof=[];n=len(m.ids)
 ids=['T0599','T0749'];ix=[m.index[i] for i in ids]
 check([code(m.scenarios['A'][i]) for i in ids]==['5;76','33;61'],'factor levels')
 if not export:saved=read(here/'factor_proof.csv');check(len(saved)==n and [r['id'] for r in saved]==m.ids,'factor ids')
 proof=[[i] for i in m.ids];names=[]
 for label in ['M0','AB','A']:
  for mask in range(4):
   v=m.values[label].copy()
   for j,q in enumerate(ix):v[q]=a[q] if mask&(1<<j) else m.values['M0'][q]
   d=m.charges[v[:,None],v[None,:]];e=d==2;np.fill_diagonal(e,False)
   key=label+'_'+str(mask);names.append(key)
   if export:
    import random
    from witness import solve
    clique,c=solve(e.copy(),random.Random(2),key)
    ar=np.array([(-1 if i in clique else 1)*k for i,k in enumerate(c)])
   else:ar=np.array([int(r[key]) for r in saved])
   C=ar<0;count=int(sum(C));x=abs(ar)
   check(e[C,:][:,C].sum()==count*(count-1),'witness clique')
   check(not (e&(x[:,None]==x[None,:])).any() and len(set(x))==count and min(x)==1,'coloring')
   for r,t in zip(proof,ar):r.append(t)
   rows.append([key,label,int(mask&1!=0),int(mask&2!=0),int(e.sum())//2,count])
 save(export,'factor_proof','id '+' '.join(names),proof)
 save(export,'factors','scenario background T0599_add76 T0749_add61 I exact_groups',rows)
if __name__=='__main__':main('--search' in sys.argv)
