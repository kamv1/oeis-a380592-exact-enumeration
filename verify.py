#!/usr/bin/env python3
"""Compile and reproducibly verify OEIS A380592 with exact integer counts."""
import argparse
import csv
import hashlib
import itertools
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
import time

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "src" / "a380592.cpp"

def reference_terms():
    with (ROOT / "data" / "terms.csv").open(newline="") as file:
        return {int(r["n"]): int(r["exact_count"]) for r in csv.DictReader(file)}

def brute(n):
    """Independent direct enumeration for n<=4, with labeled matches."""
    if not 1 <= n <= 4:
        raise ValueError("Brute force is intentionally limited to 1..4.")
    matches = [(i,j) for i in range(n) for j in range(n) if i != j]
    total = 0
    for outcomes in itertools.product(((3,0),(1,1),(0,3)), repeat=len(matches)):
        scores = [0]*n
        for (i,j),(a,b) in zip(matches,outcomes):
            scores[i] += a
            scores[j] += b
        total += all(s == scores[0] for s in scores)
    return total

def run_exact(binary, n):
    start = time.monotonic()
    result = subprocess.run([str(binary), str(n)], check=True, capture_output=True, text=True)
    scores = {}
    total = None
    for line in result.stdout.splitlines():
        match = re.search(r"score=(\d+) count=(\d+)", line)
        if match:
            scores[int(match[1])] = int(match[2])
        if line.startswith("TOTAL "):
            total = int(line.split()[1])
    if total is None or set(scores) != set(range(2*(n-1), 3*(n-1)+1)) or sum(scores.values()) != total:
        raise RuntimeError(f"Incomplete or inconsistent result for n={n}")
    return total, scores, time.monotonic() - start

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-n", type=int, choices=range(1,11), default=9)
    parser.add_argument("--min-n", type=int, choices=range(1,11), default=1)
    parser.add_argument("--compiler", default=os.environ.get("CXX","g++"))
    parser.add_argument("--skip-brute", action="store_true", help="Skip independent brute-force check for n<=4")
    parser.add_argument("--output", type=Path, help="Optional JSON output (exact counts as strings)")
    args = parser.parse_args()
    if args.min_n > args.max_n:
        parser.error("--min-n must be <= --max-n")
    ref = reference_terms()
    with (ROOT / "data" / "by_score.csv").open(newline="") as f:
        subtotals = {(int(r["n"]), int(r["common_points"])):int(r["exact_count"]) for r in csv.DictReader(f)}
    report = {"sequence":"A380592", "source_sha256":hashlib.sha256(SOURCE.read_bytes()).hexdigest(), "results":{}}
    with tempfile.TemporaryDirectory(prefix="a380592-") as directory:
        binary = Path(directory) / "a380592"
        subprocess.run([args.compiler,"-O3","-DNDEBUG","-std=c++17",str(SOURCE),"-o",str(binary)],check=True)
        for n in range(args.min_n,args.max_n+1):
            total, scores, elapsed = run_exact(binary,n)
            if total != ref[n]:
                raise RuntimeError(f"Total mismatch n={n}: {total} != {ref[n]}")
            for p,v in scores.items():
                if (n,p) in subtotals and v != subtotals[n,p]:
                    raise RuntimeError(f"Score subtotal mismatch n={n}, p={p}")
            if n<=4 and not args.skip_brute and brute(n)!=total:
                raise RuntimeError(f"Independent brute-force mismatch n={n}")
            print(f"n={n}: {total} | PASS | {elapsed:.3f} s",flush=True)
            report["results"][str(n)]={"total":str(total),"by_score":{str(p):str(v) for p,v in scores.items()},"seconds":elapsed}
    if args.output:
        args.output.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print("All requested checks passed.")
if __name__ == "__main__":
    main()
