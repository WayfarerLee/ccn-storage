"""Post hoc replication starting from a certified minimum coloring in all 5500 cases."""
from simulate import P,design,table,test
from check_trials import prepare,audit
import json,io,sys,csv
import numpy as np
def key(r):return r['scope'],r['n'],r['rep']
def main():
    pools,A=prepare(P)
    ref={key(q):q for q in map(json.loads,(P/'refined.jsonl').read_text('utf8').splitlines())}
    minima=list(csv.DictReader(io.StringIO((P/'minimum.csv').read_text('utf-8-sig'))))
    change=0
    buf=io.StringIO(newline='');w=csv.writer(buf)
    w.writerow(['scope','n','rep','changed','K0','K','M','light_I','plan_I','light_C','plan_C','post_C'])
    with (P/'trials.jsonl').open()as f:
        for line,z in zip(f,minima,strict=True):
            t=json.loads(line)
            changed=t['U']!=int(z['K0'])
            if changed:
                change+=1
                u=int(z['K0']);r=ref[key(t)]
                sel=pools[t['scope']][t['sample']]
                B=A[np.ix_(sel,sel)]
                np.fill_diagonal(B,0)
                c=np.array(r['colors']);sizes=np.bincount(c).tolist()
                plan=design(sizes,table(B==2,c,u),table(B==1,c,u))
                t.update(plan);t.update(U=u,colors=c.tolist(),post_C=int(((B==1)&(c[:,None]==c)).sum())//2)
                audit(t,pools,A)
            w.writerow([*key(t),int(changed)]+[t[k]for k in ['U','K','M','light_I','plan_I','light_C','plan_C','post_C']])
    test(change==75,'count')
    f=P/'minimum_start.csv'
    if '--check'in sys.argv:test(f.read_bytes().replace(b'\r\n',b'\n')==buf.getvalue().encode('utf-8-sig').replace(b'\r\n',b'\n'),'sensitivity')
    else:f.write_bytes(buf.getvalue().encode('utf-8-sig'))
    print('PASS 75 changed starts recomputed and independently checked, 5425 retained')
    for s,n in sorted(set((x['scope'],x['n'])for x in minima)):
        sub=[x for x in csv.DictReader(io.StringIO(buf.getvalue()))if x['scope']==s and x['n']==n]
        print(s,n,'N',len(sub),'lower I',sum(int(x['plan_I'])<int(x['light_I'])for x in sub),'higher C',sum(int(x['plan_C'])>int(x['light_C'])for x in sub),'median M, light I, plan I, light C, plan C',*[float(np.median([int(x[k])for x in sub]))for k in ('M','light_I','plan_I','light_C','plan_C')])
if __name__=='__main__':main()
