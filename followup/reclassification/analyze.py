"""Rebuild fixed-layout sensitivity, read-only except explicit --export to a new folder."""
from pathlib import Path
from collections import Counter,defaultdict
from itertools import combinations
from fractions import Fraction
import argparse,csv,io,sys,math
import numpy as np
from rules import nums,code,resolve
here=Path(__file__).resolve().parent
root=here.parents[1]
def read(path):return list(csv.DictReader(Path(path).open(encoding='utf-8-sig',newline='')))
def check(ok,what):
 if not ok:raise ValueError(what)
def dat(k):return read(root/k)
def byid(k):
 rows=dat(k);ref={r['id']:r for r in rows}
 check(len(rows)==len(ref)==767,k)
 return ref
def mk():
 materials=byid('data/materials.csv')
 ids=sorted(materials)
 A=read(here/'ratings.csv');st=read(here/'structures.csv')
 check(len(A)==len(st)==208,'structure coverage')
 W={r['id']:r for r in A};check(set(W)=={i for i in ids if materials[i]['evidence']=='definition'},'208 target ids')
 S={r['code']:r for r in st}
 cards=defaultdict(list)
 for row in read(here/'cards.csv'):cards[row['code']].append(nums(row['groups']))
 groups={i:nums(materials[i]['groups']) for i in ids}
 scenarios={k:groups.copy() for k in ['M0','S1','S2','S3','A','B','Wide','AB']}
 report=[];samples=[]
 for i in sorted(W):
  w=W[i];s=S[w['a_code']];g=groups[i];a,b=nums(w['a_groups']),nums(w['b_groups']);c=nums(s['proposal'])
  check(tuple(resolve(s))==(s['proposal'],s['status'],s['note']),w['a_code'])
  pa=w['a_status']=='제안' and bool(a);pb=w['b_status']=='제안' and bool(b);pc=s['status']=='제안' and bool(c)
  dc=cards[w['a_code']]
  eligible=pa and pb and pc and a==b==c and all(x==c for x in dc)
  wide=c.copy();features=s['features'].split(';')
  if c and 'C=C' in features:wide.add(28)
  if c and 'benzene' in features:wide.add(16)
  if pa and pb and a==b:scenarios['AB'][i]=a
  if eligible:scenarios['S1'][i]=c
  if pc:scenarios['S2'][i]=c
  for label,proposal in [('A',a),('B',b),('S3',c),('Wide',wide)]:
   if proposal:scenarios[label][i]=proposal
  report.append([i,w['a_code'],materials[i]['evidence_level'],code(g),code(a),code(b),code(c),int(eligible),int(pc),code(c-g) if c else '',code(g-c) if c else '',len(dc),sum(x==c for x in dc)])
  samples.append((materials[i]['evidence_level'],g,a,b,c,pa,pb,pc,eligible))
 summary=[]
 for stratum in ['all']+sorted({v[0] for v in samples}):
  portion=[v for v in samples if v[0]==stratum or stratum=='all']
  for name,f,j,k,l in [('AB',2,3,5,6),('A0',2,1,5,None),('B0',3,1,6,None),('C0',4,1,7,None),('S1_0',4,1,8,None)]:
   for mode in ('nonempty','proposed'):
    if name=='S1_0' and mode=='nonempty':continue
    xs=[(x[f],x[j]) for x in portion if x[f] and x[j] and (mode=='nonempty' or (x[k] and (l is None or x[l])))]
    both=sum(a==b for a,b in xs)
    summary.append([stratum,name,mode,len(portion),len(xs),both,len(xs)-both,sum(not a&b for a,b in xs),f'{sum(len(a&b)/len(a|b) for a,b in xs)/len(xs):.6f}' if xs else ''])
 return ids,scenarios,report,summary
def build():
 rules={}
 for r in dat('data/group_pairs.csv'):
  a,b=int(r['group_a']),int(r['group_b'])
  rules[a,b]=rules[b,a]={'Compatible':0,'Caution':1,'Incompatible':2}[r['compatibility']]
 check(len(rules)==68**2,'all rules')
 return rules
class Model:
 def __init__(self):
  self.ids,self.scenarios,self.report,self.summary=mk()
  self.ii,self.jj=np.triu_indices(len(self.ids),1)
  self.index={x:i for i,x in enumerate(self.ids)}
  self.level={r[0]:r[2] for r in self.report}
  rules=build()
  tuples=sorted({tuple(sorted(x)) for model in self.scenarios.values() for x in model.values()})
  self.codes={x:i for i,x in enumerate(tuples)}
  self.charges=np.array([[max(rules[g,h] for g in a for h in b) for b in tuples] for a in tuples],dtype=np.uint8)
  self.values={}
  for label,sc in self.scenarios.items():
   self.values[label]=np.array([self.codes[tuple(sorted(sc[i]))] for i in self.ids])
 def score(self,label):
  v=self.values[label];return self.charges[v[:,None],v[None,:]]
 def layouts(self):
  num=byid('certificates/allocations/minimum.csv');rt=byid('followup/route/route.csv')
  other=byid('certificates/allocations/other.csv'); base=byid('certificates/allocations/minimum_groups.csv')
  for k in range(1,50):
   for name,rows,col in [('free',num,'K'),('parent',rt,'group'),('cell',rt,'color')]:
    yield name,k,np.array([int(rows[x][col+str(k)]) for x in self.ids])
  yield 'mean',3,np.array([int(other[x]['mean_K3']) for x in self.ids])
  yield 'base48',48,np.array([int(base[x]['base']) for x in self.ids])
def validate(m,proof):
 evidence=read(proof)
 def val(label):
  rows={z['id']:z for z in evidence if z['scenario']==label}
  check(len(rows)==767 and set(rows)==set(m.ids),label)
  p=m.score(label);sc=m.scenarios[label]
  ii=[j for j,i in enumerate(m.ids) if rows[i]['clique']=='1']
  colors=np.array([int(rows[i]['color']) for i in m.ids])
  check(all(p[u,v]==2 for u,v in combinations(ii,2)),'invalid clique '+label)
  check(not np.any((p[m.ii,m.jj]==2)&(colors[m.ii]==colors[m.jj])),'invalid coloring '+label)
  check(min(colors)==1 and max(colors)==len(set(colors)),'color labels')
  return len(ii),len(set(colors))
 check(len(evidence)==len(m.scenarios)*767,'proof size')
 return {k:val(k) for k in m.scenarios}
def tables(m,proof):
 yield 'comparison',['id','code','stratum','original','a','b','proposal','s1_eligible','s2_eligible','added','removed','linked_cards','matching_cards'],m.report
 yield 'agreement',['stratum','contrast','scope','total','compared','same','different','disjoint','mean_jaccard'],m.summary
 bounds=validate(m,proof)
 ii,jj=m.ii,m.jj
 pair=[];single=[];overall=[];layout=[];blame=[];changes=[]
 old=m.score('M0');base=old[ii,jj];nested={}
 for what,k,x in m.layouts():
  check(len(set(x))==(min(k,49) if what!='cell' else max(48,k)),'partition size')
  nested[what,k]=x
 for k in range(1,50):
  u=nested['parent',k];v=nested['cell',k]
  check(len(set(zip(u,v)))==len(set(v)),'nested cells')
 for name,sc in m.scenarios.items():
  full=m.score(name);new=full[ii,jj];tc=np.bincount((base*3+new).astype(int),minlength=9)
  counts=np.bincount(new,minlength=3)
  diff=m.values[name]!=m.values['M0']
  pair.append([name,*tc])
  for j in np.where(diff)[0]:
   x=m.ids[j];r=m.charges[m.values[name][j],m.values['M0']];p=old[j]
   sel=np.arange(len(p))!=j
   bins=np.bincount((p[sel]*3+r[sel]).astype(int),minlength=9)
   single.append([name,x,code(m.scenarios['M0'][x]),code(sc[x]),sum(bins[[1,2,3,5,6,7]]),bins[2]+bins[5],bins[6]+bins[7],bins[1]+bins[7],bins[3]+bins[5]])
  if name in ('S2','AB'):
   for si in np.where(base!=new)[0]:
    changes.append([name,m.ids[ii[si]],m.ids[jj[si]],'OCI'[base[si]],'OCI'[new[si]]])
  cnt={};bad=0
  for (what,k),x in nested.items():
   same=x[ii]==x[jj];w=np.bincount(new[same],minlength=3)
   mean=''
   if k==3 and what in ('free','mean'):
    scores=[]
    for j in sorted(set(x)):
     size=sum(x==j)
     if size<=1:continue
     part=new[same&(x[ii]==j)]
     scores.append(Fraction(100*int(part.sum()),int(size*(size-1))))
    mean=f'{float(sum(scores)/len(scores)):.8f}'
   layout.append([name,what,k,w[2],w[1],mean]);cnt[what,k]=w[2]
   if what=='cell' and k<=48:bad+=int(w[2]>0)
   if what=='cell' and k<=48:
    a,b=ii[same&(new==2)],jj[same&(new==2)]
    for j in np.unique(np.concatenate((a,b))):
     if diff[j]:blame.append([name,k,m.ids[j],int((a==j).sum()+(b==j).sum())])
  overall.append([name,int(diff.sum()),int((base!=new).sum()),tc[2]+tc[5],tc[6]+tc[7],counts[2],counts[1],*bounds[name],cnt['base48',48],cnt['free',49],bad,max(cnt['cell',k] for k in range(1,49)),cnt['free',3],cnt['mean',3]])
  if name=='M0':check((counts[2],counts[1],bad,cnt['mean',3],cnt['free',3])==(100662,69169,0,76674,12997),'baseline')
 yield 'impact',['scenario','changed_ids','changed_pairs','new_I','lost_I','I','C','lower','upper','base48_I','initial49_I','failed_steps','worst_cell_I','free3_fixed_I','mean3_fixed_I'],overall
 yield 'transitions',['scenario','OO','OC','OI','CO','CC','CI','IO','IC','II'],pair
 yield 'one_at_a_time',['scenario','id','original','candidate','changed','new_I','lost_I','new_C','lost_C'],single
 yield 'rescore',['scenario','layout','k','I','C','mean_CHI'],layout
 yield 'cell_incidents',['scenario','k','changed_id','incident_I'],blame
 yield 'pair_changes',['scenario','id1','id2','before','after'],changes
def run():
 parser=argparse.ArgumentParser();parser.add_argument('--export',type=Path);args=parser.parse_args()
 if args.export:args.export.mkdir(exist_ok=False,parents=True)
 m=Model()
 for name,header,rows in tables(m,here/'proof.csv'):
  f=io.StringIO();w=csv.writer(f,lineterminator='\n');w.writerow(header);w.writerows(rows)
  if args.export:(args.export/(name+'.csv')).write_text(f.getvalue(),encoding='utf8',newline='\n')
  else:check(f.getvalue()==(here/(name+'.csv')).read_text(encoding='utf8'),name)
  if name=='impact':print(f.getvalue().strip())
  print('PASS',name,len(rows))
if __name__=='__main__':run()
