#!/usr/bin/env python3
"""CRT reconstruction of one score by modular arithmetic on the hybrid recurrence.

Distinct arithmetic backend, not a genuinely different counting recurrence.
Unlike the independent Fourier/CRT oracle, this is an arithmetic cross-check.
No automatic deadline; optional user budget per prime.
"""
import argparse
import math
import re
import subprocess
import tempfile
from pathlib import Path
from verify_hybrid import compile_cpp, primes

HERE=Path(__file__).resolve().parent

def reconstruct(binary,n,p,seconds=0,max_states=0):
    decisive=n*(p-2*(n-1))
    bound=math.comb(n*(n-1),decisive)*2**decisive
    product=1
    value=0
    certificates=[]
    # order=1 here: no root-of-unity restriction is needed for the DP backend.
    for q in primes(1):
        proc=subprocess.run([str(binary),str(n),str(p),str(p),"--mod",str(q),
                             "--seconds",str(seconds),"--max-states",str(max_states)],
                            capture_output=True,text=True,check=True)
        match=re.search(r"^TOTAL_MOD (\d+) modulus=(\d+)$",proc.stdout,re.M)
        if not match or int(match[2])!=q:
            raise ValueError("missing modular result")
        r=int(match[1])
        value+=product*((r-value)*pow(product,-1,q)%q)
        product*=q
        certificates.append((q,r))
        print(f"q={q}, residue={r}, combined modulus={product}",flush=True)
        if product>bound:
            if value>bound:raise AssertionError("CRT result exceeds score-specific bound")
            return value, product, bound, certificates
    raise RuntimeError("not enough primes")

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--n",type=int,required=True,choices=range(1,24))
    ap.add_argument("--score",type=int,required=True)
    ap.add_argument("--expected",type=int)
    ap.add_argument("--seconds",type=int,default=0)
    ap.add_argument("--max-states",type=int,default=0)
    a=ap.parse_args()
    n,p=a.n,a.score
    if not 2*(n-1)<=p<=3*(n-1) or a.seconds<0 or a.max_states<0:
        ap.error("score or budget out of range")
    with tempfile.TemporaryDirectory() as d:
        binary=Path(d)/"hybrid";compile_cpp(HERE/"hybrid.cpp",binary)
        v,mod,bound,cert=reconstruct(binary,n,p,a.seconds,a.max_states)
        print(f"score-specific bound={bound}; combined modulus={mod}; primes={len(cert)}")
        print(f"EXACT CRT RECONSTRUCTION n={n}, p={p}: {v}")
        if a.expected is not None and v!=a.expected:
            raise AssertionError("multi-limb vs CRT count mismatch")

if __name__=="__main__":main()
