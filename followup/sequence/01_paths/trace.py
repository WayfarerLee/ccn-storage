"""Trace public record moves with persistent labels, and sensitivity to one missing child boundary."""
from model import *
import sys
def table(file):
    with (HERE/file).open(encoding="utf-8-sig",newline="")as s:return list(csv.DictReader(s))

def emit(file,rows):
    if sys.argv[1:]==['--check']:
        need(table(file)==[{k:str(v) for k,v in row.items()}for row in rows],file)
    elif not sys.argv[1:]:write(file,rows)
    else:raise SystemExit('use --check to read')

plans={int(r['cell']):r for r in table('dest_plan.csv') if r['K']=='23'}
data={}
for pref,modes in [('',('stop23','hub','small','edge')),('target23_',('direct56','align56','pair56')),('trade23_',('low_move','no_more_C','low_C'))]:
    labels=table(pref+'assignments.csv')
    stats=table(pref+'paths.csv')
    for mode in modes:
        def state(k):
            if mode=='stop23':
                if k==49:return base49,base49
                return np.array([int(plans[x]['parent']) if plans[x]['closed_at_K'] and int(plans[x]['closed_at_K'])>=k else x for x in W]), W
            return tuple(col(labels,mode+'_'+part+str(k))for part in ['G','C'])
        data[mode]={k:(*state(k),next(r for r in stats if r['path']==mode and int(r['K'])==k))for k in range(49,22,-1)}
moves=[];steps=[];gaps=[]
for mode,states in data.items():
    counts=Counter()
    prev=base49
    last=0
    for k,(parent,cell,row)in states.items():
        if k==49:continue
        overlap,map_to_old=matched(prev,parent)
        # Every merge beyond 48 has exactly one disappearing original label, retain the rest.
        if k<48 or np.array_equal(cell,W):
            need(len(set(parent)-set(prev))==0 and sum(prev==parent)==overlap,(k,mode,'continuity'))
            current=parent
        else:
            remap=map_to_old
            current=np.array([remap[y]for y in parent])
        if k<48 and not np.array_equal(cell,W):
            # All later groups use local labels. Follow the identity chosen at K=48.
            current=np.array([remap[y]for y in parent])
        old=prior if k<48 else base49
        lost=set(old)-set(current)
        need(len(lost)==1 and len(set(current))==k and sum(old==current)==overlap,(mode,k,'loss'))
        for t in np.where(old!=current)[0]:
            counts[t]+=1
            moves.append(dict(path=mode,at_K=k,id=IDS[t],from_origin_label=old[t],to_origin_label=current[t],cell48=cell[t],move_no=counts[t]))
        need(N-overlap==int(row['step_total'])and sum(counts.values())==int(row['cum_total']),'count')
        # Keep other pairs of cells distinct and count each within-parent pair exactly once.
        if k==48:
            w=weights(cell)
            need((cell==parent).all(),'k48')
            size=Counter(cell)
        vals=[]
        for a in set(current):
            for x,y in itertools.combinations(sorted(set(cell[current==a])),2):
                vals.append(int(w[x,y]))
                if k==23:
                    gaps.append(dict(path=mode,parent_origin_label=a,cell_x=x,cell_y=y,size_x=size[x],size_y=size[y],exposed_I=w[x,y]))
        need(sum(vals)==int(row['initial_I']) and all(vals),'pairs')
        steps.append(dict(path=mode,K=k,retired_origin_label=next(iter(lost)),moves=N-overlap,cumulative=sum(counts.values()),distinct=len(counts),repeats=sum(counts.values())-len(counts),extra_cells=48-k,pre_I=sum(vals),delta_I=sum(vals)-last,post_I=icost(cell),post_C=ccost(cell),parents_split=sum(len(set(cell[current==a]))>1 for a in set(current)),max_child_count=row['largest_cells_in_parent'],cell_pairs=len(vals),min_one_join_I=min(vals,default=0),max_one_join_I=max(vals,default=0)))
        last=sum(vals)
        prev=parent;prior=current
    t=steps[-1]
    print(mode,*(t[a]for a in ['cumulative','distinct','repeats','parents_split','max_child_count','cell_pairs','min_one_join_I','max_one_join_I']))
emit('moves23.csv',moves);emit('steps23.csv',steps);emit('single_join23.csv',gaps)
print('PASS',len(moves),'record changes,',len(steps),'steps,',len(gaps),'single pair tests at K23')

