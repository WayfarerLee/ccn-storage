"""Verify nested witnesses from a public CCN repository. Standard library only.
Usage: python -B audit.py PATH_TO_REPO [PATH_TO_WITNESSES_CSV ...]
Does not load solver data, does not search for a lower bound.
"""
from pathlib import Path
import sys,csv,hashlib,itertools,collections,json,re
P=Path(__file__).resolve().parent
R=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else P.parent/'ccn-review-verified'
def require(ok,msg):
 if not ok:raise ValueError(msg)
def rows(path):
 with path.open(encoding='utf-8-sig',newline='')as stream:return list(csv.DictReader(stream))
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
mat=R/'data/materials.csv';pairs=R/'data/group_pairs.csv'
V={m['id']:m['groups'].split(';')for m in rows(mat)}
require(len(V)==767,'records')
grade={tuple(sorted([row['group_a'],row['group_b']])):row['compatibility']for row in rows(pairs)}
require(len(grade)==2346,'rules')
all_pairs=0;edges=[]
for a,b in itertools.combinations(V,2):
 all_pairs+=1
 if any(grade[tuple(sorted((i,j)))]=='Incompatible' for i in V[a]for j in V[b]):edges.append((a,b))
require(all_pairs==293761 and len(edges)==100662,'edge count')
print('Full census',len(V),'records',all_pairs,'pairs',len(edges),'incompatible')
for path in [mat,pairs]:print('SHA256',path.name,digest(path))
free=rows(R/'certificates/allocations/minimum.csv')
orig=rows(R/'followup/isolation/witnesses_12_15.csv')
def count(a):return sum(a[v]==a[u]for v,u in edges)
def audit(path):
 print('SHA256',path.name,digest(path))
 records=rows(path)
 keys=list(records[0]);ks=[int(s[5:])for s in keys if re.fullmatch(r'group[0-9]+',s)]
 require(ks and keys==['target_id']+[s+str(k)for k in ks for s in ('group','color')],'column schema')
 require(len(records)==len(V) and [row['target_id']for row in records]==list(V),'record order')
 for k in ks:
  g={a['target_id']:int(a['group'+str(k)])for a in records}
  c={a['target_id']:int(a['color'+str(k)])for a in records}
  require(set(g.values())==set(range(1,k+1)),'parent count')
  require(set(c.values())==set(range(1,49)),'cell count')
  require(len({(g[t],c[t])for t in V})==48,'refinement')
  require(count(c)==0,'cell conflict')
  value=count(g)
  basic=count({r['id']:r['K'+str(k)]for r in free})
  require(value>=basic,'free minimum')
  old='n/a';delta='n/a'
  if 'group'+str(k)in orig[0]:
   old=count({r['target_id']:r['group'+str(k)]for r in orig});delta=old-value
   require(delta>=0,'worse than original')
  info='T0752' if c['T0025']==c['T0752']else 'T0798,T0681' if c['T0089']==c['T0681']else 'T0798,T0738'
  print('PASS K',k,'free',basic,'old',old,'current',value,'improvement',delta,'n',len(g),'parents',len(set(g.values())),'cells',len(set(c.values())),'final',count(c),'branch',info)
paths=list(map(Path,sys.argv[2:]))or sorted(P.glob('witnesses_*.csv'))
require(paths,'no witnesses')
for f in paths:audit(f)
print('PASS nested allocation costs only. No proof of lower bounds or global optimality.')
