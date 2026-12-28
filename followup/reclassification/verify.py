"""Run the public reclassification checks. Standard dependencies, no downloads."""
from analyze import *
import subprocess as sp
def main():
 for script in ['rules','analyze','factors','forms','diagnostics','nested','repair','crosscheck']:
  command=[sys.executable,'-B',str(here/(script+'.py'))]
  if script=='crosscheck':command.append(str(root))
  result=sp.run(command,capture_output=True,encoding='utf8')
  if result.returncode:raise RuntimeError(result.stdout+result.stderr)
  print('PASS',script,flush=True)
 defs=read(here/'definitions.csv')
 allowed={int(r['id']) for r in defs}
 check(len(allowed)==68,'68 NOAA definitions')
 def index(name,key):
  z=read(here/(name+'.csv'));check(len(z)==len(set(r[key] for r in z))==208,name)
  return {r[key]:r for r in z}
 st=index('structures','code');ans=index('ratings','id');cmp=index('comparison','id')
 check({a['a_code'] for a in ans.values()}==set(st)=={'A%03d'%i for i in range(1,209)},'A labels')
 check({a['b_code'] for a in ans.values()}=={'B%03d'%i for i in range(1,209)},'B labels')
 for r in ans.values():
  for k in ['a_','b_']:
   check(r[k+'status'] in ('보류','제안') and nums(r[k+'groups'])<=allowed and r[k+'basis'] and 'https://' in r[k+'source'],r['id'])
 sds=read(here/'sds.csv')
 check(len(sds)==232 and set(x['code'] for x in sds)==set(st),'SDS coverage')
 check(all(all(x.values()) and x['url'].startswith(('http:','https:')) for x in sds),'SDS fields')
 check(len(read(here/'cards.csv'))==45,'card count')
 check(len(set(r['code'] for r in read(here/'cards.csv')))==31,'card coverage')
 print('PASS evidence indexes, including SDS records. Identity and chemical validity require external review.')
 if '--structure' in sys.argv:sp.run([sys.executable,'-B',str(here/'structure.py')],check=True)
if __name__=='__main__':main()
