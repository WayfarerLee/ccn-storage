"""All analyses use one inventory, not one chemical pair, as one experimental repeat."""
from pathlib import Path
import json,sys,csv,io,hashlib,math
from collections import Counter
from statistics import NormalDist
import numpy as np
from check_trials import prepare,check
P=Path(__file__).resolve().parent
def read(f):return list(csv.DictReader(io.StringIO((P/f).read_text('utf-8-sig'))))
def emit(f,rows):
    b=io.StringIO(newline='');w=csv.DictWriter(b,fieldnames=list(rows[0]))
    w.writeheader();w.writerows(rows)
    if '--check'in sys.argv:check((P/f).read_bytes().replace(b'\r\n',b'\n')==b.getvalue().encode('utf-8-sig').replace(b'\r\n',b'\n'),f)
    else:(P/f).write_bytes(b.getvalue().encode('utf-8-sig'))
def key(y):return y['scope'],int(y['n']),int(y['rep'])
def wilson(a,n):
    p=a/n;z=NormalDist().inv_cdf(.975)
    d=1+z*z/n;t=p+z*z/(2*n);h=z*math.sqrt((p*(1-p)+z*z/(4*n))/n)
    return (max(0.,(t-h)/d),min(1.,(t+h)/d))
def summary():
    design=(P/'design.json').read_bytes().replace(b'\r\n',b'\n')
    check(hashlib.sha256(design).hexdigest()=='604493e144421e4aab62d29b12c401a462aabe579bcc03b39a2b329d62c34d2b','design')
    arms=json.loads(design.decode('utf-8-sig'))['arms']
    expect=[(s,n,j)for s,n,b in arms for j in range(1,b+1)]
    a=read('metrics.csv');m=read('matched.csv');q=read('minimum.csv')
    check(all(list(map(key,r))==expect for r in [a,m,q]),'complete original order')
    pools,mat=prepare(P)
    pop={};popstats=[]
    for s,pool in pools.items():
        ns=np.bincount(pool,minlength=len(mat)).astype('int64')
        freq=ns[:,None]*ns[None,:]-np.diag(ns);nn=len(pool)
        pairs=nn*(nn-1)//2
        v=[int(freq[mat==g].sum())//2 for g in range(3)]
        check(sum(v)==pairs,'population')
        pop[s]=v[2]/pairs
        popstats.append(dict(scope=s,N=nn,profiles=int((ns>0).sum()),pairs=pairs,I=v[2],C=v[1],compatible=v[0],I_pct=round(100*pop[s],6)))
    emit('populations.csv',popstats)
    check(len(a)==5500,'count')
    with (P/'trials.jsonl').open() as f:
        for j,line in enumerate(f):
            r=json.loads(line)
            check({k:str(v)for k,v in r.items()if type(v)!=list}==a[j],'metrics vs trials')
            check(all(a[j][t]==q[j][t]for t in ['L','U','G']),'proof linkage')
        check(j+1==len(a),'row counts')
    summaries=[];rates=[];trend=[];stats=[];hist=[];exceptions=[]
    for s,n,b in arms:
        idx=[i for i,z in enumerate(expect)if z[:2]==(s,n)]
        x={k:np.array([float(t[i][k])for i in idx])for t in (a,m,q) for k in t[0] if k not in ['scope','n','proof']}
        check((x['K0']<=np.minimum(x['U'],x['G'])).all()and (x['K0']>=x['L']).all(),'bounds')
        x['I_pct']=200*x['I']/(n*(n-1));x['extra']=x['U']-x['K']
        x['gain_I']=x['light_I']-x['plan_I'];x['added_C']=x['plan_C']-x['light_C']
        x['matched_gain_I']=x['fixed_I']-x['plan_I']
        x['pct_gain_I']=x['gain_I']*100/x['light_I']
        x['gap']=x['U']-x['K0']
        h=dict(scope=s,n=n,repeats=b)
        for k,v in x.items():
            if k=='rep':continue
            avg=float(v.mean());se=float(v.std(ddof=1)/math.sqrt(b))
            pct=[float(t)for t in np.percentile(v,[0,5,50,95,100])]
            stats.append(dict(**h,measure=k,mean=round(avg,6),mcse=round(se,6),minimum=pct[0],p05=round(pct[1],6),median=pct[2],p95=round(pct[3],6),maximum=pct[4]))
        for k,c in sorted(Counter(x['K0']).items()):hist.append(dict(**h,K0=int(k),count=c))
        row=dict(**h,population_I_pct=round(100*pop[s],6),mean_I_pct=round(float(x['I_pct'].mean()),6),mean_I_mcse_pp=round(float(x['I_pct'].std(ddof=1)/math.sqrt(b)),6),early_proof=int(sum(x['U']==x['L'])),original_minimum=int(sum(x['U']==x['K0'])),K0_min=int(min(x['K0'])),K0_max=int(max(x['K0'])))
        for k in ('K0','U','G','K','M','extra','light_I','plan_I','gain_I','pct_gain_I','light_C','plan_C','added_C','post_C','fixed_I','fixed_C','cap4_I'):
            row[k+'_median']=round(float(np.median(x[k])),4)
        summaries.append(row)
        for y,z in [('U','G'),('K0','G'),('plan_I','light_I'),('plan_C','light_C'),('post_C','base_C'),('plan_I','hub_I'),('cap4_I','light_I'),('plan_I','fixed_I'),('plan_C','fixed_C'),('plan_I','expected_I'),('plan_C','expected_C'),('plan_peak','light_peak')]:
            dif=x[y]-x[z]
            less=int(sum(dif<0));equal=int(sum(dif==0));more=b-less-equal
            lo,hi=wilson(less,b)
            rates.append(dict(**h,metric=y,reference=z,less=less,equal=equal,more=more,pct_less=round(100*less/b,5),wilson95_low=round(100*lo,5),wilson95_high=round(100*hi,5)))
            if y=='U' or (y=='plan_I'and z in ('fixed_I','expected_I')):
                for j in np.flatnonzero(dif>0):
                    exceptions.append(dict(**h,rep=int(j)+1,metric=y,reference=z,observed=x[y][j],comparison=x[z][j],K0=int(x['K0'][j])))
        if s=='all'and n==300:
            for R in (10,30,100,300,500,1000,1500,2000,2500):
                v=x['gain_I'][:R]
                trend.append(dict(repeats=R,mean_gain_I=round(float(v.mean()),5),mcse_gain_I=round(float(v.std(ddof=1)/math.sqrt(R)),5),median_gain_I=float(np.median(v)),min_K0_median=float(np.median(x['K0'][:R])),nonimprovement_upper_95_pct=round(100*(1-.05**(1/R)),6) if min(v)>0 else ''))
    check(all(t['less']+t['equal']+t['more']==t['repeats'] and 0<=t['pct_less']<=100 and t['wilson95_low']-0.0001<=t['pct_less']<=t['wilson95_high']+0.0001 for t in rates),'rates')
    emit('summary.csv',summaries);emit('statistics.csv',stats);emit('rates.csv',rates)
    emit('K0_histogram.csv',hist);emit('convergence.csv',trend);emit('exceptions.csv',exceptions)
    print('PASS 7 fixed arms, 5500 unique trial keys, full score crosswalk, paired contrasts, K0 histograms and Monte Carlo summaries')
if __name__=='__main__':summary()
