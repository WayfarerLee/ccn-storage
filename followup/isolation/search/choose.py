"""Select the best layouts produced by solve.cpp, preserving the baseline if tied."""
from pathlib import Path
import json, csv, sys
P=Path(__file__).resolve().parent
R=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else P.parent/'ccn-review-verified'
src=R/'followup/isolation/witnesses_12_15.csv'
base=list(csv.DictReader(src.open(encoding='utf-8-sig')))
data=json.loads((P/'classes.json').read_text())
ids=data['ids']; cls=data['cls']
assert ids==[m['target_id']for m in base]
limits={12:469,13:374,14:302,15:242}
def build(lo,hi):
 rows=[dict(target_id=v)for v in ids];results=[]
 for k in range(lo,hi+1):
  def cost(f):return int(f.read_text().split()[2])
  q=sorted(P.glob(f'*_{k}_best.txt'),key=lambda f:(cost(f),f.name))
  a,b='group'+str(k),'color'+str(k)
  if q and cost(q[0])<limits.get(k,100662):
   f=q[0]
   key,branch,val,*z=map(int,f.read_text().split())
   x=z[:172];y=z[172:]
   assert key==k and len(y)==48 and set(y)==set(range(k)) and x[:48]==list(range(48))
   for v,j in zip(rows,cls):v[a]=y[x[j]]+1;v[b]=x[j]+1
   results.append((k,val,branch,f.name))
  else:
   for v,m in zip(rows,base):v[a]=m[a];v[b]=m[b]
   results.append((k,limits[k],0,'public'))
 name=f'witnesses_{lo}_{hi}.csv'
 with (P/name).open('w',encoding='utf-8',newline='') as f:
  sw=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
  sw.writeheader();sw.writerows(rows)
 print(name,results)
build(12,15)
build(5,11)
