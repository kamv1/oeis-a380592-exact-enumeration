#!/usr/bin/env python3
"""Checkpoint exact contributions of first-team outcome multisets.

Each branch fixes the labeled first team's two-fixture outcomes against all
opponents, groups equal score outcomes, and computes a residual (n-1)-team
coefficient. Its weight restores labels and individual fixture outcomes.
The sum over all possible multisets is the full common-score coefficient.
No automatic time or state cap. Completed root branches are reusable, even
if a score has not finished. The in-progress branch's memo is not saved.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import os
import re
import subprocess
import tempfile

HERE=Path(__file__).resolve().parent
SRC=HERE/"hybrid_checkpoint.cpp"
A=(0,1,2,3,4,6)
B=(6,4,2,3,1,0)
W=(1,2,1,2,2,1)

def compositions(n,k):
    if k==1:
        yield (n,)
    else:
        for i in range(n+1):
            for tail in compositions(n-i,k-1): yield (i,)+tail

def branch_plan(n,p):
    ans={}
    for c in compositions(n-1,6):
        if sum(a*x for a,x in zip(A,c))!=p:continue
        if any(x and not 0<=p-b<=6*(n-2) for b,x in zip(B,c)):continue
        weight=math.factorial(n-1)
        for x in c:weight//=math.factorial(x)
        for w,x in zip(W,c):weight*=w**x
        remaining=sum((p-b)*x for b,x in zip(B,c))
        decisive=remaining-2*(n-1)*(n-2)
        m=(n-1)*(n-2)
        cap=math.comb(m,decisive)*2**decisive if 0<=decisive<=m else 0
        key="_".join(map(str,c))
        ans[key]=(weight,cap)
    return ans

def atomic_json(path,data):
    with tempfile.NamedTemporaryFile(dir=path.parent,prefix=path.name+".",delete=False,mode="w") as f:
        json.dump(data,f,indent=2);f.write("\n");f.flush();os.fsync(f.fileno());tmp=Path(f.name)
    tmp.replace(path)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--n",type=int,default=14,choices=range(3,24))
    ap.add_argument("--score",type=int,required=True)
    ap.add_argument("--output-dir",type=Path,default=Path("root_results"))
    ap.add_argument("--engine",choices=("checkpoint","minimum-draw"),default="checkpoint")
    ap.add_argument("--binary",type=Path,help="Optional precompiled engine (must be built from current source)")
    ap.add_argument("--merge-only",action="store_true")
    ap.add_argument("--plan-only",action="store_true")
    a=ap.parse_args()
    n,p=a.n,a.score
    if not 2*(n-1)<=p<=3*(n-1):ap.error("score outside feasible interval")
    source=SRC if a.engine=="checkpoint" else HERE/"hybrid_mindraw.cpp"
    sha=hashlib.sha256(source.read_bytes()).hexdigest()
    plan=branch_plan(n,p)
    if a.plan_only:
        print(json.dumps({"n":n,"score":p,"root_branches":len(plan),"source_sha256":sha},indent=2));return
    directory=a.output_dir/f"n{n}_p{p}"
    directory.mkdir(parents=True,exist_ok=True)
    # Restrict reads to expected filenames; validate every saved branch.
    def read(key):
        path=directory/(key+".json")
        if not path.exists():return None
        rec=json.loads(path.read_text())
        if (rec.get("n"),rec.get("score"),rec.get("branch"),rec.get("source_sha256"))!=(n,p,key,sha):
            raise ValueError(f"incompatible branch: {key}")
        v=int(rec["count"]);w,cap=plan[key]
        if rec.get("weight")!=str(w) or str(v)!=rec["count"] or not 0<=v<=w*cap or v%w:
            raise ValueError(f"invalid branch contribution: {key}")
        return v
    done={k:v for k in plan if (v:=read(k)) is not None}
    def save_summary():
        missing=sorted(set(plan)-set(done))
        subtotal=sum(done.values())
        D=n*(p-2*(n-1));bound=math.comb(n*(n-1),D)*2**D
        if subtotal>bound:raise ValueError("score subtotal exceeds rigorous bound")
        summary={"n":n,"score":p,"source_sha256":sha,"branches_total":len(plan),
                 "branches_complete":len(done),"missing_branches":missing,
                 "partial_sum":str(subtotal),"status":"incomplete" if missing else "complete"}
        if not missing:
            with (HERE/"results/prime_congruences.csv").open(newline="") as f:
                for r in csv.DictReader(f):
                    if int(r["n"])==n and int(r["common_points"])==p and subtotal%int(r["prime"])!=int(r["residue"]):
                        raise ValueError("full-score orbit congruence failed")
            summary["count"]=str(subtotal)
        atomic_json(directory/"summary.json", summary)
        return summary
    print(f"n={n}, p={p}: {len(done)}/{len(plan)} branches saved",flush=True)
    save_summary()
    if not a.merge_only and len(done)<len(plan):
        with tempfile.TemporaryDirectory() as d:
            binary=a.binary.resolve() if a.binary else Path(d)/"hybrid"
            if not a.binary:
                subprocess.run(["g++","-O3","-DNDEBUG","-std=c++17",str(source),"-o",str(binary)],check=True)
            skip=Path(d)/"skip.txt";skip.write_text("\n".join(done)+"\n")
            cmd=[str(binary),str(n),str(p),str(p),"--root-branches",str(skip)]
            with subprocess.Popen(cmd,stdout=subprocess.PIPE,text=True,bufsize=1) as proc:
                seen_plan=False
                for line in proc.stdout:
                    line=line.rstrip()
                    m=re.fullmatch(r"PLAN n=(\d+) score=(\d+) branches=(\d+)",line)
                    if m:
                        if tuple(map(int,m.groups()))!=(n,p,len(plan)):raise ValueError("root plan mismatch")
                        seen_plan=True;continue
                    m=re.fullmatch(r"BRANCH ([0-9_]+) count=(\d+) states=(\d+) elapsed=([0-9.eE+\-]+)s",line)
                    if m:
                        key,count,states,elapsed=m.groups()
                        if not seen_plan or key not in plan or key in done:raise ValueError("unexpected branch")
                        w,cap=plan[key];v=int(count)
                        if not 0<=v<=w*cap or v%w:raise ValueError("branch bound/multiplicity mismatch")
                        rec={"n":n,"score":p,"branch":key,"weight":str(w),"count":count,
                             "source_sha256":sha,"states":int(states),"elapsed":float(elapsed)}
                        atomic_json(directory/(key+".json"),rec);done[key]=v
                        save_summary()
                        print(f"n={n} p={p} branch {len(done)}/{len(plan)}: {key}; elapsed={elapsed}s",flush=True)
                    else: print(line,flush=True)
                if proc.wait()!=0: print("Engine ended without completing all branches.",flush=True)
    result=save_summary()
    print(json.dumps(result,indent=2))
    if result["status"]!="complete":print("No complete coefficient is asserted.",flush=True)

if __name__=="__main__":main()
