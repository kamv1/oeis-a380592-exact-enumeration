#!/usr/bin/env python3
"""Regression of new exact state models and resumable root decomposition."""
import argparse,csv,json,re,subprocess,tempfile
from pathlib import Path
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent

def compile_one(src,path):
    subprocess.run(["g++","-O3","-DNDEBUG","-std=c++17",str(src),"-o",str(path)],check=True)

def result(engine,n):
    r=subprocess.run([str(engine),str(n)],capture_output=True,text=True,check=True)
    vals={int(p):int(v) for p,v in re.findall(r"^n=\d+ score=(\d+) count=(\d+)",r.stdout,re.M)}
    total=int(re.search(r"^TOTAL (\d+)$",r.stdout,re.M)[1])
    if set(vals)!=set(range(2*(n-1),3*(n-1)+1)) or sum(vals.values())!=total:
        raise AssertionError("incomplete score spectrum")
    return vals,total

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--max-n",type=int,choices=range(1,10),default=8)
    a=ap.parse_args()
    with (ROOT/"data/terms.csv").open() as f:
        terms={int(r["n"]):int(r["exact_count"]) for r in csv.DictReader(f)}
    with (ROOT/"data/by_score.csv").open() as f:
        spectrum={(int(r["n"]),int(r["common_points"])):int(r["exact_count"]) for r in csv.DictReader(f)}
    with tempfile.TemporaryDirectory() as d:
        d=Path(d)
        degree=d/"degree";mindraw=d/"mindraw";checkpoint=d/"checkpoint"
        compile_one(HERE/"degree_spectrum.cpp",degree)
        compile_one(HERE/"hybrid_mindraw.cpp",mindraw)
        compile_one(HERE/"hybrid_checkpoint.cpp",checkpoint)
        for n in range(1,a.max_n+1):
            a1,t1=result(degree,n);a2,t2=result(mindraw,n);a3,t3=result(checkpoint,n)
            if not a1==a2==a3 or not t1==t2==t3==terms[n]:raise AssertionError(f"mismatch for n={n}")
            if any(spectrum.get((n,p),c)!=c for p,c in a1.items()):raise AssertionError("known spectrum mismatch")
            print(f"PASS n={n} three state implementations: {t1}",flush=True)
        out=d/"root"
        cmd=["python3",str(HERE/"run_root_shards.py"),"--n","8","--score","18","--output-dir",str(out),"--binary",str(checkpoint)]
        subprocess.run(cmd,check=True,capture_output=True,text=True)
        s=json.loads((out/"n8_p18/summary.json").read_text())
        if s["status"]!="complete" or s["count"]!="1539621478666647502" or s["branches_complete"]!=46:
            raise AssertionError("root branch reconstruction failed")
        subprocess.run(cmd+["--merge-only"],check=True,capture_output=True,text=True)
        print("PASS 46 root contributions and merge-only resume")
if __name__=="__main__":main()
