"""Freeze the uncertainty sets from public inputs. A max is taken on each pair.
Pointwise upper envelopes are NOT necessarily ratings by any one assessor.
"""
import csv, json, sys, math
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
RC=HERE.parent/'reclassification'
sys.path.insert(0,str(RC))
from analyze import Model, build, read, check, byid, nums, code
G='T0599'
S='T0749'
RANGES=('Duo','Consensus','Legacy','Review','Mix','Cards')

def forms(group,extra):
    return [frozenset([group]+([extra] if x&1 else [])+([100] if x&2 else [])) for x in range(4)]

def matrix(ids,sets,book):
    kinds=sorted({tuple(sorted(v)) for v in sets.values()})
    loc={g:i for i,g in enumerate(kinds)}
    ix=[loc[tuple(sorted(sets[i]))] for i in ids]
    m=np.array([[max(book[a,b] for a in p for b in q) for q in kinds] for p in kinds],np.uint8)
    d=m[np.ix_(ix,ix)]
    np.fill_diagonal(d,0)
    return d

def scenario_grid(m):
    """Recompute only the affected rows for the 16 combinations in each background."""
    book=build()
    for key,sets in m.scenarios.items():
        z=m.score(key)
        np.fill_diagonal(z,0)
        for a,g in enumerate(forms(5,76)):
            for b,s in enumerate(forms(33,61)):
                d=z.copy()
                both={G:g,S:s}
                for i,group in both.items():
                    j=m.index[i]
                    for k,mid in enumerate(m.ids):
                        if k!=j:
                            d[j,k]=d[k,j]=max(book[p,q] for p in group for q in both.get(mid,sets[mid]))
                yield key,a,b,d

def options(m,wide=False):
    op={i:{frozenset(v[i]) for v in m.scenarios.values()} for i in m.ids}
    op[G].update(forms(5,76))
    op[S].update(forms(33,61))
    for r in read(ROOT/'data/alternative_groups.csv'):
        op[r['id']].add(frozenset(nums(r['alternative_groups'])))
    if wide:
        for r in read(ROOT/'data/same_cas_cards.csv'):
            op[r['id']].add(frozenset(nums(r['groups'])))
        link={r['a_code']:r['id'] for r in read(RC/'ratings.csv')}
        for r in read(RC/'cards.csv'):
            op[link[r['code']]].add(frozenset(nums(r['groups'])))
        for r in json.loads((ROOT/'certificates/minimum_groups.json').read_text(encoding='utf-8-sig')):
            for mid,x in r.get('changes',{}).items():
                op[mid].add(frozenset(nums(x)))
    return op

def envelopes(m):
    # Both extra groups are optional. The largest pair of sets dominates all subsets.
    book=build()
    tops={}
    for key,sets in m.scenarios.items():
        tops[key]=matrix(m.ids,{**sets,G:{5,76,100},S:{33,61,100}},book)
    yield 'Duo',tops['M0']
    yield 'Consensus',np.maximum(tops['M0'],tops['AB'])
    old={i:set(p) for i,p in m.scenarios['M0'].items()}
    for r in read(ROOT/'data/alternative_groups.csv'):
        old[r['id']].update(nums(r['alternative_groups']))
    old[G].update([76,100]);old[S].update([61,100])
    yield 'Legacy',matrix(m.ids,old,book)
    yield 'Review',np.maximum.reduce(list(tops.values()))
    for label in ['Mix','Cards']:
        op=options(m,label=='Cards')
        yield label,matrix(m.ids,{i:set.union(set(),*v) for i,v in op.items()},book)

def starts(m):
    t=byid('followup/route/route.csv')
    return {k:np.array([int(t[i]['group'+str(k)]) for i in m.ids]) for k in (48,49)}

def tally(d,x=None):
    if x is not None:d=d*(x[:,None]==x[None,:])
    return tuple(int((d==s).sum())//2 for s in (2,1))
