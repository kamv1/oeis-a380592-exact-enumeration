#!/usr/bin/env python3
"""Verify the released partial table against independent fixture orbit counts."""
import csv
import json
import math
import hashlib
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
    published={}
    with (HERE/"results/partial_scores.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            n,p,v=map(int,(row["n"],row["common_points"],row["exact_count"]))
            published[n,p]=v
            decisive=n*(p-2*(n-1))
            if not 2*(n-1)<=p<=3*(n-1) or not 0<=v<=comb(n*(n-1),decisive)*2**decisive:
                raise AssertionError("count out of bounds")
            if not all(v%q==r for q,r in checks[n,p]):
                raise AssertionError(f"congruence mismatch: n={n}, p={p}")
            print(f"PASS n={n}, p={p}, modulo {[q for q,_ in checks[n,p]]}")
    print("All reported partial counts satisfy independent congruences (necessary only).")
    cert=json.loads((HERE/"results/n14_p28_crt_certificate.json").read_text())
    n,p=cert["n"],cert["common_points"]
    d=n*(p-2*(n-1))
    bound=comb(n*(n-1),d)*2**d
    value,product=0,1
    for row in cert["residues"]:
        q,r=int(row["prime"]),int(row["residue"])
        if q<2 or any(q%k==0 for k in range(2,math.isqrt(q)+1)) or math.gcd(product,q)!=1 or not 0<=r<q:
            raise AssertionError("invalid CRT modulus/residue")
        value+=product*((r-value)*pow(product,-1,q)%q)
        product*=q
    if product<=bound or product!=int(cert["moduli_product"]) or bound!=int(cert["score_bound"]) or value>bound:
        raise AssertionError("insufficient CRT product or incorrect bound")
    if value!=int(cert["reconstructed_count"]) or value!=int(cert["multi_limb_count"]) or value!=published[n,p]:
        raise AssertionError("CRT count mismatch")
    if cert["source_sha256"]!=hashlib.sha256((HERE/"hybrid.cpp").read_bytes()).hexdigest():
        raise AssertionError("certificate source hash mismatch")
    print(f"PASS n={n}, p={p}: five-prime arithmetic certificate reconstructs {value}") 
    print("Recorded residues have been checked and reconstructed; rerun modular computations to independently reproduce them.")
    p38=json.loads((HERE/"results/n14_p38_degree_certificate.json").read_text())
    n,p=p38["n"],p38["common_points"]
    cross=p38["cross_check"]
    if int(p38["count"])!=published[n,p] or cross["count"]!=p38["count"] or not cross["match"]:
        raise AssertionError("degree-vs-scalar certificate mismatch")
    if p38["source_sha256"]!=hashlib.sha256((HERE/"degree_spectrum.cpp").read_bytes()).hexdigest():
        raise AssertionError("degree engine source hash mismatch")
    if cross["source_sha256"]!=hashlib.sha256((HERE/"hybrid_mindraw.cpp").read_bytes()).hexdigest():
        raise AssertionError("minimum-draw engine source hash mismatch")
    for evidence in (p38,cross):
        import re
        match=re.search(r"^n=14 score=38 count=(\d+)",evidence["output"],re.M)
        if not match or match[1]!=p38["count"]:raise AssertionError("count missing from raw output")
    print("PASS n=14, p=38: degree-vs-scalar certificate records and hashes match")


if __name__=="__main__":
    main()
