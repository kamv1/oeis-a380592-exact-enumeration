#!/usr/bin/env python3
"""Resumable score sharding. Merge a total only when ALL scores exist.

Run on separate machines with disjoint score ranges and copy their result JSON
files into one directory. Do not treat the hashes as third-party attestation.
"""
import argparse
import concurrent.futures
import csv
import hashlib
import json
from math import comb
import re
import subprocess
import tempfile
import time
from pathlib import Path

HERE=Path(__file__).resolve().parent
SOURCE=HERE/"hybrid.cpp"

def atomic_json(path,data):
    # Distinct temp name allows concurrent unrelated writers.
    with tempfile.NamedTemporaryFile(dir=path.parent,prefix=path.name+".",delete=False,mode="w") as f:
        json.dump(data,f,indent=2)
        f.write("\n")
        tmp=Path(f.name)
    tmp.replace(path)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--n",type=int,default=14,choices=range(1,24))
    ap.add_argument("--min-score",type=int)
    ap.add_argument("--max-score",type=int)
    ap.add_argument("--seconds",type=int,default=0,help="Optional per-shard time budget; zero means no limit")
    ap.add_argument("--max-states",type=int,default=0,help="Optional memo-state budget; zero means no limit")
    ap.add_argument("--jobs",type=int,default=1,choices=range(1,9))
    ap.add_argument("--output-dir",type=Path,default=Path("shard_results"))
    ap.add_argument("--merge-only",action="store_true")
    a=ap.parse_args()
    n=a.n; low=2*(n-1); high=3*(n-1)
    lo=low if a.min_score is None else a.min_score
    hi=high if a.max_score is None else a.max_score
    if not low<=lo<=hi<=high or a.seconds<0 or a.max_states<0:
        ap.error("invalid score interval or negative budget")
    directory=a.output_dir;directory.mkdir(parents=True,exist_ok=True)
    sha=hashlib.sha256(SOURCE.read_bytes()).hexdigest()
    checks={}
    with (HERE/"results/prime_congruences.csv").open(newline="") as f:
        for r in csv.DictReader(f):
            if int(r["n"])==n:
                checks.setdefault(int(r["common_points"]),[]).append((int(r["prime"]),int(r["residue"])))
    def record_path(p): return directory/f"n{n}_p{p}.json"
    def validate(p,rec):
        if (rec.get("source_sha256"),rec.get("n"),rec.get("common_points"),rec.get("status"))!=(sha,n,p,"complete"):
            raise ValueError(f"unverified/incompatible shard n={n} p={p}")
        count=int(rec["count"])
        decisive=n*(p-2*(n-1))
        if str(count)!=rec["count"] or not 0<=count<=comb(n*(n-1),decisive)*2**decisive:
            raise ValueError("invalid exact count")
        if any(count%q!=r for q,r in checks.get(p,[])):
            raise ValueError(f"orbit congruence failed at n={n}, p={p}")
        return count
    def existing(p):
        path=record_path(p)
        if not path.exists():return None
        rec=json.loads(path.read_text())
        return validate(p,rec)
    missing=[p for p in range(lo,hi+1) if existing(p) is None]
    if missing and not a.merge_only:
        with tempfile.TemporaryDirectory() as d:
            binary=Path(d)/"hybrid"
            subprocess.run(["g++","-O3","-DNDEBUG","-std=c++17",str(SOURCE),"-o",str(binary)],check=True)
            def one(p):
                start=time.monotonic()
                cmd=[str(binary),str(n),str(p),str(p),"--seconds",str(a.seconds),"--max-states",str(a.max_states)]
                try:
                    r=subprocess.run(cmd,capture_output=True,text=True,timeout=(a.seconds+45 if a.seconds else None))
                except subprocess.TimeoutExpired:
                    print(f"n={n}, p={p}: INCOMPLETE (external wall clock limit)",flush=True);return
                if r.returncode!=0:
                    print(f"n={n}, p={p}: INCOMPLETE ({r.stderr.strip() or r.returncode})",flush=True);return
                values=re.findall(r"^n=(\d+) score=(\d+) count=(\d+)",r.stdout,re.M)
                if len(values)!=1 or tuple(map(int,values[0][:2]))!=(n,p):
                    raise RuntimeError("unexpected output")
                rec={"n":n,"common_points":p,"count":values[0][2],"status":"complete",
                     "source_sha256":sha,"seconds":time.monotonic()-start,
                     "engine_args":cmd[1:],"stdout":r.stdout,"stderr":r.stderr}
                validate(p,rec)
                atomic_json(record_path(p),rec)
                print(f"n={n}, p={p}: COMPLETE",flush=True)
            with concurrent.futures.ThreadPoolExecutor(max_workers=a.jobs) as ex:
                list(ex.map(one,missing))
    vals={p:existing(p) for p in range(low,high+1)}
    done={str(p):str(c) for p,c in vals.items() if c is not None}
    missing=[p for p,c in vals.items() if c is None]
    summary={"n":n,"source_sha256":sha,"completed_scores":done,"missing_scores":missing,
             "status":"incomplete" if missing else "complete"}
    if not missing:
        total=sum(map(int,done.values()))
        if total>3**(n*(n-1)): raise ValueError("total exceeds sample space")
        summary["total"]=str(total)
    atomic_json(directory/f"n{n}_summary.json",summary)
    print(json.dumps(summary,indent=2))
    if missing: print("No full a(n) is asserted; missing scores must be computed.")

if __name__=="__main__":
    main()
