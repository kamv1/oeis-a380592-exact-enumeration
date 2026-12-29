#!/usr/bin/env python3
"""Independent arithmetic/combinatorial checks of the published data.

No calls to the C++ enumeration engine. Standard-library Python only.
"""
import csv
from collections import Counter
from decimal import Decimal, localcontext
from math import comb, factorial
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUTCOMES = ((3,0), (1,1), (0,3))
# OEIS A007080, https://oeis.org/A007080 ; n=9,10
EULERIAN = {9: 17658221702361472, 10: 569773219836965265152}

def near_minimum(n):
    """Weighted derangements: distinguish the two scheduled fixtures."""
    d = [1] + [0]*n
    for m in range(2, n+1):
        d[m] = sum(comb(m-1,k-1)*factorial(k-1)*
                   (2 if k == 2 else 2**k)*d[m-k]
                   for k in range(2,m+1))
    return d[n]

def orbits(items, action):
    unseen = set(items)
    while unseen:
        start = min(unseen)
        orbit = [start]
        x = action(start)
        while x != start:
            orbit.append(x)
            x = action(x)
        unseen.difference_update(orbit)
        yield orbit

def fixed_count(perm):
    """Count leagues fixed by a team permutation using ordered match orbits.

    In a fixed league, all teams in a vertex orbit have equal points.
    So it suffices to track one representative's score in each vertex orbit.
    """
    n = len(perm)
    reps = [o[0] for o in orbits(range(n), lambda i: perm[i])]
    fixtures = [(i,j) for i in range(n) for j in range(n) if i != j]
    dp = Counter({(0,)*len(reps):1})
    for orbit in orbits(fixtures, lambda ij: (perm[ij[0]],perm[ij[1]])):
        choices = Counter()
        for home, away in OUTCOMES:
            delta = [0]*n
            for i,j in orbit:
                delta[i] += home
                delta[j] += away
            choices[tuple(delta[i] for i in reps)] += 1
        nxt = Counter()
        for t, count in dp.items():
            for d, weight in choices.items():
                u = tuple(x+y for x,y in zip(t,d))
                if max(u) <= 3*(n-1):
                    nxt[u] += count*weight
        dp = nxt
    return sum(v for t,v in dp.items() if len(set(t)) == 1)

def require(condition, label):
    if not condition:
        raise AssertionError(label)
    print("PASS:",label)

def main():
    with (ROOT / "data/terms.csv").open(newline="") as f:
        totals = {int(r["n"]):int(r["exact_count"]) for r in csv.DictReader(f)}
    with (ROOT / "data/by_score.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    for n in (9,10):
        values = {int(r["common_points"]):int(r["exact_count"])
                  for r in rows if int(r["n"]) == n}
        low,high = 2*(n-1),3*(n-1)
        require(set(values)==set(range(low,high+1)), f"n={n} all feasible scores")
        require(sum(values.values())==totals[n], f"n={n} exact subtotal sum")
        require(all(0 <= c <= 3**(n*(n-1)) for c in values.values()),
                f"n={n} nonnegative bounded counts")
        require(values[low]==1, f"n={n} all-draw endpoint")
        require(values[low+1]==near_minimum(n),
                f"n={n} weighted derangement identity: {near_minimum(n)}")
        require(values[high]==EULERIAN[n], f"n={n} A007080 no-draw endpoint")
        with localcontext() as ctx:
            ctx.prec=35
            mode=max(values,key=values.get)
            probability=Decimal(totals[n])/Decimal(3**(n*(n-1)))
            fraction=Decimal(values[mode])/Decimal(totals[n])
            print(f"n={n}: uniform-model tie probability={probability:.12E}; "
                  f"modal score={mode}; conditional share={fraction:.8%}")
    # Order-9 cyclic action: non-fixed orbits under its order-3 subgroup
    # of the generator's third power have full size 9.
    tau3=tuple((i+3)%9 for i in range(9))
    fix9=fixed_count(tau3)
    require(totals[9]%9==fix9%9, f"n=9 mod 9; Fix(tau^3)={fix9}")
    tau7=(1,2,3,4,5,6,0,7,8)
    fix7=fixed_count(tau7)
    require(totals[9]%7==fix7%7, f"n=9 mod 7; Fix(7-cycle)={fix7}")
    print("All scientific cross-checks passed.")

if __name__ == "__main__":
    main()
