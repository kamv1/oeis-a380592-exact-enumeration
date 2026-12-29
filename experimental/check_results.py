#!/usr/bin/env python3
"""Verify the released partial table against independent fixture orbit counts."""
import csv
from math import comb
from pathlib import Path
from orbit_checks import records

HERE=Path(__file__).resolve().parent
def main():
    expected=list(records())
    with (HERE/"results/prime_congruences.csv").open(newline="") as f:
        actual=[{k:int(v) for k,v in r.items()} for r in csv.DictReader(f)]
    if actual!=expected: raise AssertionError("regenerated congruences differ")
    checks={}
    for r in actual:
        checks.setdefault((r["n"],r["common_points"]),[]).append((r["prime"],r["residue"]))
    with (HERE/"results/partial_scores.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            n,p,v=map(int,(row["n"],row["common_points"],row["exact_count"]))
            decisive=n*(p-2*(n-1))
            if not 2*(n-1)<=p<=3*(n-1) or not 0<=v<=comb(n*(n-1),decisive)*2**decisive:
                raise AssertionError("count out of bounds")
            if not all(v%q==r for q,r in checks[n,p]):
                raise AssertionError(f"congruence mismatch: n={n}, p={p}")
            print(f"PASS n={n}, p={p}, modulo {[q for q,_ in checks[n,p]]}")
    print("All reported partial counts satisfy independent congruences (necessary only).")

if __name__=="__main__":
    main()
