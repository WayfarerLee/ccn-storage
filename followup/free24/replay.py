"""Free K=2..4: companion cross-check. Run with the repository path as argument."""
import sys
import argparse
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
from itertools import combinations, product
from pathlib import Path
import random
import os
import subprocess
import shutil
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "free56"))
from verify import require, read, graph


def compile_checker(folder):
    name = os.environ.get("CXX")
    command = shutil.which(name) if name else next(
        (shutil.which(x) for x in ("g++", "clang++", "cl") if shutil.which(x)), None)
    require(command, "C++17 compiler not found. On Windows use the x64 Native Tools prompt.")
    source = Path(__file__).resolve().with_name("check.cpp")
    out = Path(folder).resolve() / ("check.exe" if os.name == "nt" else "check")
    if Path(command).stem.lower() == "cl":
        args = ["/nologo", "/std:c++17", "/EHsc", "/utf-8", "/O2", str(source), f"/Fe:{out}"]
    else:
        args = ["-std=c++17", "-O2", str(source), "-o", str(out)]
    subprocess.run([command, *args], cwd=folder, check=True)
    return out


def make(nbr,k):
    classes=defaultdict(list)
    for x in nbr: classes[frozenset(nbr[x])].append(x)
    size={v[0]:len(v) for v in classes.values()}
    order=sorted(size,key=lambda i:(-len(nbr[i])*size[i],i))
    remain=set(order)
    cliques=[]; levels=[]
    for u in [1,2,3]:
        pool={i for i in remain if min(3,size[i])==u}
        while pool:
            allowed=pool.copy(); clique=[]
            while allowed:
                x=max(allowed,key=lambda i:(len(nbr[i]&allowed),len(nbr[i]),i))
                clique.append(x)
                allowed &= nbr[x]
            if len(clique)<=k: break
            cliques.append(clique)
            levels.append(u*u)
            pool-=set(clique)
            remain-=set(clique)
    tags={x:i for i,c in enumerate(cliques) for x in c}
    return [levels,[tags.get(x,-1) for x in order],
            *[[size[x]*size[y]*int(y in nbr[x]) for y in order] for x in order]]


def check(exe,k,target,data,pool,parts,depth,reject=False):
    levels,tags=data[:2]
    rows=[[len(tags),k,target,len(levels)],*data]
    payload="\n".join(" ".join(map(str,r)) for r in rows)+"\n"
    def launch(index):
        p=subprocess.run([str(exe),str(index),str(parts),str(depth)],
                         input=payload,text=True,capture_output=True)
        require(p.returncode==(3 if reject else 0),(k,target,p.returncode,p.stdout,p.stderr))
        a,b,c,f,n=map(int,p.stdout.split())
        require([a,b,c]==[index,parts,depth],"unexpected shard")
        return f,n
    values=list(pool.map(launch,range(parts)))
    require(len(values)==parts and len({f for f,n in values})==1,"frontier mismatch")
    return values[0][0],sum(n for f,n in values)


def examples(exe,pool):
    rng=random.Random(12351)
    for k in (2,3,4):
        for j in range(12):
            n=7
            tags=[0,0,0,1,1,-1,-1]
            levels=[rng.randint(1,4),rng.randint(1,4)]
            edge=[[0]*n for _ in range(n)]
            for i,r in combinations(range(n),2):
                bonus=levels[tags[i]] if tags[i]==tags[r] and tags[i]>=0 else 0
                edge[i][r]=edge[r][i]=rng.randint(0,10)+bonus
            opt=min(sum(edge[i][r] for i,r in combinations(range(n),2) if c[i]==c[r])
                    for c in product(range(k),repeat=n))
            data=[levels,tags,*edge]
            check(exe,k,opt,data,pool,1,0)
            check(exe,k,opt+1,data,pool,1,0,True)
    print("PASS 36 exhaustive toy graphs and 36 incorrect objectives rejected",flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("--workers",type=int,default=4)
    p.add_argument("--max-k",type=int,choices=[2,3,4],default=4)
    a=p.parse_args()
    nbr=graph(a.root)
    rows=read(a.root,"certificates/allocations/minimum.csv")
    with TemporaryDirectory() as t, ThreadPoolExecutor(a.workers) as pool:
        exe=compile_checker(t)
        examples(exe,pool)
        for k,parts,depth in [(2,1,0),(3,13,7),(4,127,8)]:
            if k>a.max_k:break
            allocation={r["id"]:int(r[f"K{k}"]) for r in rows}
            require(len(rows)==len(allocation) and allocation.keys()==nbr.keys()
                    and set(allocation.values())==set(range(1,k+1)),"invalid allocation")
            target=sum(allocation[i]==allocation[j] for i in nbr for j in nbr[i] if i<j)
            data=make(nbr,k)
            f,n=check(exe,k,target,data,pool,parts,depth)
            print(f"PASS K={k} witness=lower={target} cliques={len(data[0])} "
                  f"parts={parts} depth={depth} frontier={f} nodes={n}",flush=True)


if __name__=="__main__":
    main()
