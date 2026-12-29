# Numerical validation and numerical certificate protocol

The purpose of validation is not merely to check that the magnitude appears plausible. It is to establish exact arithmetic, correct modeling, and reproducibility, and to distinguish necessary checks from sufficient certificates.

## 1. Validation hierarchy

| Method | Evidence available | What it can establish |
|---|---|---|
| Direct enumeration of labeled fixtures | n≤4 | Independent full totals at small n |
| Combinatorial correctness proof and exact DP | Baseline n≤10; hybrid partial data through n=23 | Exact count conditional on correct implementation |
| Independent roots-of-unity / CRT | Every common-score coefficient for n≤6 | Independent complete spectrum at those sizes |
| Baseline vs hybrid recurrence | Every score at n=9,10; n=11 p=22,23 | Regression / implementation consistency; same underlying recurrence |
| Weighted derangement and Eulerian digraph endpoints | n=14 p=26,27,39 | Independently calculated identities or external endpoint benchmark |
| Independent fixture-orbit enumeration | n=14 all scores, modulo 7 and 13; prime n=11,13,23 | Necessary residues; never sufficient alone |
| Multi-prime residual DP arithmetic | Five-prime n=14 p=28 certificate completed | Arithmetic certification; same residual recurrence |
| Independent external replication | Invited | Third-party implementation / review |

## 2. Exact score-specific integer bound

For common score p, the number of decisive matches is D=n(p−2(n−1)). Choose which D of the M=n(n−1) distinct fixtures are decisive; each has two possible winners, all others are draws. Therefore

```
0 <= N_n(p) <= binomial(M,D)*2^D.
```

This bound is rigorously derived from the sample space, not a statistical estimate. The full score sum must also be no more than 3^M. Bounds are checked for all persisted partial scores and merged exact shards.

## 3. Worked example: n=14, p=28

The exact hybrid computation returned

```
N_14(28) = 658159334825336030020572328064
```

There are 182 matches, of which exactly 28 are decisive and 154 are draws. The score-specific upper bound is:

```
binomial(182,28) * 2^28 = 188579441901636007931534647931451652177920.
```

Two independent permutation actions provide the following numerical evidence:

| order | exact fixed count at p=28 | required residue | observed residue |
|---:|---:|---:|---:|
|7|40294|2|2|
|13|0|0|0|

These imply N_14(28)≡65 (mod 91). Many other integers satisfy this condition, so it does not uniquely verify the decimal result. The exact count is produced by a mathematically justified enumeration; a full independent Fourier/CRT or other algorithm at n=14 has not yet been completed.

**Completed numerical certificate.** Five distinct prime-modulus runs of the separate arithmetic backend gave:

| prime | computed residue |
|---:|---:|
|1000000007|27298613|
|999999937|306711877|
|999999929|872876464|
|999999893|558229050|
|999999883|76381157|

Their product is 999999649000044501997649558037241001391982409, greater than the rigorous score-specific bound. CRT reconstruction is exactly 658159334825336030020572328064, matching the multi-limb count, all decimal digits. [Machine-readable certificate with raw outputs and source SHA-256](../experimental/results/n14_p28_crt_certificate.json). Any independently obtained residues from those primes determine at most one nonnegative integer within the bound. The completed recursive modular computations check arithmetic against the multi-limb result; it still shares the combinatorial recurrence. For the strongest possible verification, compute the residues via an independent coefficient extraction algorithm.

### New cross-check: n=14, p=38

The degree-spectrum engine and forced-minimum-draw scalar engine both computed exactly 4260671198746540853546885757527114881089959295164127824. The former explicitly tracks wins and losses; the latter tracks scores, using the rigorously forced minimum draw quotas. They are distinct state implementations of related exact elimination recurrences. The independent fixture-orbit residues 4 mod 7 and 0 mod 13 agree. See [both raw executions and source hashes](../experimental/results/n14_p38_degree_certificate.json).

## 4. Reproducible commands

```bash
python3 verify.py --max-n 10
python3 tests/scientific_checks.py
python3 experimental/verify_hybrid.py --max-n 10 --fourier-n 6
python3 experimental/check_results.py

# Modular arithmetic certificate via the same recurrence, not an independent algorithm:
python3 experimental/verify_modular.py --n 14 --score 28 --expected 658159334825336030020572328064

# Full n=14 result must include all fourteen score-specific records:
python3 experimental/run_shards.py --n 14 --output-dir n14_results
```

The final two commands can be expensive. No automatic time limit is imposed; optionally set user-selected budgets. Completed score shards are saved; unfinished internal search states are not checkpointed.

## 5. Acceptance criteria for n=14 and n=23

1. All feasible common-score coefficients computed as exact nonnegative decimal strings.
2. Each coefficient respects its own combinatorial upper bound; the sum respects the full sample-space bound.
3. Known low/high endpoint checks pass; every independent group-action residue matches.
4. Record source SHA-256, compiler flags, environment, exact counts and output; make artifacts available.
5. Run multiple-prime arithmetic checks with product greater than the rigorous coefficient bounds, and preferably compute at least a second, independent full count or modular coefficient algorithm.
6. Report only a full term when no score is missing. Limit claims to the strength of actual evidence; external review and OEIS editorial acceptance remain distinct.

See [partial results](../experimental/results/partial_scores.csv), [prime congruences](../experimental/results/prime_congruences.csv), [hybrid derivation](HYBRID_METHOD.md) and [scientific research note](RESEARCH_NOTE.md).
