#!/usr/bin/env python3
"""Prime-order fixture-orbit congruences, independent of both counting engines.

For order q prime, nonfixed assignments form orbits of size q.
Hence each exact score coefficient equals its fixed count modulo q.
"""
import argparse
import csv
import math
from collections import Counter
from pathlib import Path

OUTCOMES = ((3,0), (1,1), (0,3))

def cycle_perm(n,q):
    """Disjoint q-cycles with the remaining teams fixed."""
    if q>n or q<2 or any(q%d==0 for d in range(2,math.isqrt(q)+1)):
        raise ValueError("q must be prime and at most n")
    return tuple((i//q)*q+((i%q+1)%q) if i<n//q*q else i for i in range(n))

def orbit_partition(items,action):
    unseen=set(items)
    while unseen:
        first=min(unseen)
        orbit=[first]
        x=action(first)
        while x!=first:
            orbit.append(x)
            x=action(x)
        unseen.difference_update(orbit)
        yield orbit

def fixed_spectrum(n,q):
    perm=cycle_perm(n,q)
    reps=[o[0] for o in orbit_partition(range(n),lambda i:perm[i])]
    if len(reps)>4:
        raise ValueError("too many representative dimensions; choose a large prime")
    fixtures=[(i,j) for i in range(n) for j in range(n) if i!=j]
    dp=Counter({(0,)*len(reps):1})
    for orb in orbit_partition(fixtures,lambda f:(perm[f[0]],perm[f[1]])):
        choices=Counter()
        for a,b in OUTCOMES:
            v=[0]*n
            for i,j in orb:
                v[i]+=a;v[j]+=b
            choices[tuple(v[i] for i in reps)]+=1
        nd=Counter()
        for t,c in dp.items():
            for d,w in choices.items():
                r=tuple(x+y for x,y in zip(t,d))
                if max(r)<=3*(n-1): nd[r]+=c*w
        dp=nd
    return {p:dp[(p,)*len(reps)] for p in range(2*(n-1),3*(n-1)+1)}

def records():
    for n,primes in ((11,(11,)),(13,(13,)),(14,(7,13)),(23,(23,))):
        for q in primes:
            spec=fixed_spectrum(n,q)
            if q==n:
                for p,f in spec.items():
                    k=p-2*(n-1)
                    assert f==math.comb(n-1,k)*2**k
            for p,f in spec.items():
                yield {"n":n,"common_points":p,"prime":q,"fixed_count":f,"residue":f%q}

def write_records(path):
    with Path(path).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=["n","common_points","prime","fixed_count","residue"])
        w.writeheader()
        w.writerows(records())

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,default=Path("congruences.csv"))
    a=ap.parse_args()
    write_records(a.output)
    print("Independent fixture-orbit congruences saved:", a.output)
