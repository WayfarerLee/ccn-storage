"""Generate each data cell in the integrated dissertation tables from reviewed outputs."""
from pathlib import Path
import csv,io,json,sys,statistics
from collections import Counter
F=Path(__file__).resolve().parent
A=F/'sequence'/'01_paths'
B=F/'random'
T=F/'manuscript'
def read(p):return list(csv.DictReader(io.StringIO(p.read_text(encoding='utf-8-sig'))))
def show(t):
    x=float(t)
    return f'{int(x):,}' if x.is_integer() else f'{x:,.1f}'
def values(r,fields):return [show(r[k])for k in fields.split()]
def tables():
    steps={(r['path'],int(r['K'])):r for r in read(A/'steps23.csv')}
    roots={int(r['K']):r for r in read(A/'movement_bounds.csv')}
    def one(k):
        r=steps['stop23',k]
        if roots[k]['lb']!=r['cumulative']:raise ValueError(k)
        return [k,*values(r,'moves cumulative extra_cells pre_I post_I post_C')]
    yield 40,'23군까지의 연속 축소와 내부 구획의 유지','steps23.csv movement_bounds.csv',[
        ['도착 군 수','이동','누적 이동','추가 칸','격리 전 I','격리 후 I','격리 후 C'],
        *(one(k)for k in [48,40,32,27,26,25,24,23])]
    routes=[('hub','집중'),('stop23','분산'),('small','소규모 우선'),('edge','비적합 우선'),('direct56','공개 56쌍'),('low_move','이동 절감'),('no_more_C','절충'),('low_C','주의 절감')]
    def item(mode,label):
        r=steps[mode,23]
        return [label,*values(r,'cumulative distinct'),max(int(steps[mode,k]['moves'])for k in range(23,49)),*values(r,'max_child_count pre_I post_C')]
    yield 41,'동일한 48구획 조건에서 23군에 도달하는 경로의 비교','steps23.csv moves23.csv',[
        ['경로','누적 이동','고유 기록','최대 이동','최대 칸','격리 전 I','격리 후 C'],
        *(item(*z)for z in routes)]
    caps=json.loads((A/'cap23.json').read_text(encoding='utf-8-sig'))
    yield 42,'누적 이동 41건의 고정 배치에서 군별 칸 수 한도와 비적합 쌍','cap23.json cap23_paths.csv',[
        ['군별 칸 수 상한']+[r['cap']for r in caps],
        ['격리 전 하한']+[r['lower']for r in caps],
        ['실제 배치의 I']+[r['attained']for r in caps]]
    cells={(r['path'],int(r['extra'])):int(r['residual_I'])for r in read(A/'all_budgets23.csv')}
    budgets=[0,1,5,10,15,20,24,25,26]
    yield 43,'23군에서 추가 칸 수에 따른 잔류 비적합 쌍','all_budgets23.csv budget23.csv',[
        ['추가 칸']+budgets,*([title]+[cells.get((name,b),'—')for b in budgets]for title,name in [('분산','stop23'),('절충','no_more_C'),('기본 52쌍','free')])]
    labs={'all':'전체','strict':'일대일','novel':'등록번호 제외','holdout':'구성까지 제외'}
    yield 44,'CAMEO 카드의 표집 범위와 비적합 관계','population.csv populations.csv',[
        ['표집 범위','카드 수','그룹 조합','전체 쌍','비적합 쌍','비율(%)'],
        *([labs[r['scope']],*values(r,'N profiles pairs I'),f"{float(r['I_pct']):.2f}"]for r in read(B/'populations.csv'))]
    data=read(B/'summary.csv')
    data.sort(key=lambda r:(list(labs).index(r['scope']),int(r['n'])))
    yield 45,'재고 구성과 표본 크기에 따른 최소 독립 구획 수','summary.csv minimum.csv K0_histogram.csv',[
        ['표집 범위','표본','반복','최솟값 범위','중앙값','첫 탐색 달성'],
        *([labs[r['scope']],*values(r,'n repeats'),r['K0_min']+'~'+r['K0_max'],*values(r,'K0_median original_minimum')]for r in data)]
    yield 46,'동일한 이동량에서 도착군 선택에 따른 격리 전 관계의 비교','summary.csv metrics.csv',[
        ['표집 범위','표본','이동','크기 I','CCN I','크기 C','CCN C'],
        *([labs[r['scope']],*values(r,'n M_median light_I_median plan_I_median light_C_median plan_C_median')]for r in data)]
    rates={(r['scope'],int(r['n']),r['metric'],r['reference']):r for r in read(B/'rates.csv')}
    def compare(n,metric,ref,t):
        return [t,n,metric[-1],*values(rates['all',n,metric,ref],'less equal more')]
    yield 47,'주 비교와 군별 구성을 맞춘 사후 대조의 회차별 결과','rates.csv matched.csv exceptions.csv',[
        ['비교 대상','표본','지표','감소','동률','증가'],
        *(compare(n,'plan_'+t,z+'_'+t,l)for n,z,l in [(300,'light','크기 기준'),(300,'fixed','같은 크기끼리 교환'),(100,'fixed','같은 크기끼리 교환')]for t in 'IC')]
    raw=read(B/'minimum.csv')
    def counts(h):
        c=Counter(x['proof']for x in h)
        return [len(h),c['clique'],c['second_clique'],c['exclusion'],sum(x['U']!=x['K0']for x in h)]
    yield 48,'최소 구획 수의 증명 방법과 첫 탐색 배치의 수정','minimum.csv refined.jsonl noncolor.jsonl',[
        ['범위','회차','최초 일치','추가 일치','배제 증명','배치 수정'],
        ['전체 300장',*map(show,counts([r for r in raw if r['scope']=='all'and r['n']=='300']))],
        ['일곱 조건',*map(show,counts(raw))]]
def render(rows):
    buf=io.StringIO(newline='');csv.writer(buf,lineterminator='\n').writerows(rows)
    return buf.getvalue()
def main(write=False):
    if write:T.mkdir(exist_ok=True)
    index=[['table','title','source','csv']]
    cells=0
    for i,title,src,rows in tables():
        dest=T/f'4.{i}.csv'
        data=render(rows)
        if write:dest.write_text(data,encoding='utf-8-sig',newline='\n')
        if dest.read_text(encoding='utf-8-sig')!=data:raise ValueError(dest)
        index.append([f'Table 4.{i}',title,' | '.join('followup/'+str((A if i<=43 else B).relative_to(F).as_posix())+'/'+name for name in src.split()),'followup/manuscript/'+dest.name])
        cells+=sum(map(len,rows[1:]))
    path=T/'index.csv'
    if write:path.write_text(render(index),encoding='utf-8-sig',newline='\n')
    if path.read_text(encoding='utf-8-sig')!=render(index):raise ValueError('table index')
    print('PASS Tables 4.40-4.48, 9 tables,',cells,'body cells including row labels')
if __name__=='__main__':main('--write'in sys.argv)
