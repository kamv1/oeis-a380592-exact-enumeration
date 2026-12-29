#!/usr/bin/env python3
"""Rebuild the hybrid and independently check counts via Fourier/CRT and identities."""
import argparse
import csv
import math
import re
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

def compile_cpp(src, dest):
    subprocess.run(["g++", "-O3", "-DNDEBUG", "-std=c++17", str(src), "-o", str(dest)], check=True)

def run_counts(binary, n, *args):
    r = subprocess.run([str(binary), str(n), *map(str,args)], capture_output=True, text=True, check=True)
    vals = {int(p):int(c) for p,c in re.findall(r"score=(\d+) count=(\d+)",r.stdout)}
    total = int(re.search(r"^TOTAL (\d+)$",r.stdout,re.M).group(1))
    if total != sum(vals.values()):
        raise AssertionError("incorrect total")
    return vals,total

def is_prime(x):
    if x<2: return False
    if x%2==0: return x==2
    return all(x%d for d in range(3,math.isqrt(x)+1,2))

def primes(order):
    p=1+order*((1_000_000_000-1)//order)
    while p>23:
        if is_prime(p): yield p
        p-=order
    raise RuntimeError("prime supply exhausted")

def crt_fourier(binary,n,max_multisets=5_000_000):
    """Use pairwise coprime moduli until product strictly exceeds 3^(n(n-1))."""
    order=4*(n-1)+1
    estimate=math.comb(n+order-1,n)
    if estimate>max_multisets:
        raise ValueError(f"Fourier multiset upper bound {estimate:,} exceeds budget")
    scores=list(range(2*(n-1),3*(n-1)+1))
    values=dict.fromkeys(scores,0)
    modulus=1
    for prime in primes(order):
        r=subprocess.run([str(binary),str(n),str(prime),str(max_multisets)],
                         capture_output=True,text=True,check=True)
        residues={int(p):int(c) for p,c in re.findall(r"score=(\d+) residue=(\d+)",r.stdout)}
        if set(residues)!=set(scores): raise AssertionError("incomplete spectrum")
        for p in scores:
            values[p]+=modulus*((residues[p]-values[p])*pow(modulus,-1,prime)%prime)
        modulus*=prime
        if modulus>3**(n*(n-1)):
            if sum(values.values())>3**(n*(n-1)): raise AssertionError("bound violated")
            return values,modulus
    raise RuntimeError("CRT reconstruction did not complete")

def prime_congruence(n, p):
    """One representative per orbit of a regular cyclic prime-order action."""
    k=p-2*(n-1)
    return math.comb(n-1,k)*pow(2,k,n)%n

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--max-n",type=int,default=9,choices=range(1,11))
    ap.add_argument("--fourier-n",type=int,default=6,choices=range(1,8))
    args=ap.parse_args()
    with (ROOT/"data/terms.csv").open() as f:
        totals={int(r["n"]):int(r["exact_count"]) for r in csv.DictReader(f)}
    with (ROOT/"data/by_score.csv").open() as f:
        sub={(int(r["n"]),int(r["common_points"])):int(r["exact_count"]) for r in csv.DictReader(f)}
    with tempfile.TemporaryDirectory() as d:
        hybrid=Path(d)/"hybrid";fourier=Path(d)/"fourier_mod"
        compile_cpp(ROOT/"experimental/hybrid.cpp",hybrid)
        compile_cpp(ROOT/"experimental/fourier_mod.cpp",fourier)
        for n in range(1,args.max_n+1):
            vals,total=run_counts(hybrid,n)
            if total!=totals[n] or any(sub.get((n,p),v)!=v for p,v in vals.items()):
                raise AssertionError(f"n={n} baseline regression")
            if n<=args.fourier_n:
                independent,mod=crt_fourier(fourier,n)
                if independent!=vals: raise AssertionError(f"n={n} independent Fourier/CRT")
                print(f"n={n}: exact Fourier-CRT spectrum matched (modulus {mod})",flush=True)
                exhaustive,_=run_counts(hybrid,n,"--no-shortcut","--dense4")
                if exhaustive!=vals: raise AssertionError("shortcut/dense table discrepancy")
            if is_prime(n):
                if any(v%n!=prime_congruence(n,p) for p,v in vals.items()):
                    raise AssertionError(f"n={n} prime-order orbit congruence")
            print(f"n={n}: {total} PASS",flush=True)
        # n=23 is an arithmetic/structural test only, not a full enumeration.
        for n in (11,23):
            vals,_=run_counts(hybrid,n,2*(n-1),2*(n-1)+1,"--dense4")
            if any(v%n!=prime_congruence(n,p) for p,v in vals.items()):
                raise AssertionError(f"n={n} endpoint congruence")
            print(f"n={n}: endpoint-only {vals}; no full count asserted",flush=True)
    print("Hybrid validation passed.")

if __name__=="__main__":
    main()
