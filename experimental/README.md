# Road to n=14 → n=23

**Research in progress.** First milestone: complete a(14) with all fourteen common-score coefficients. Second milestone: scale the exact method, with independent evidence, toward a(23). Intermediate n=11, 12 and 13 are useful profiling and validation steps, not a change to the first target. The original verified engine remains unchanged.

## Current evidence (29 December 2026)

| n | Complete score coefficients | Status |
|---:|---|---|
| 9 | 16–24 (all) | Hybrid spectrum exactly matches the established repository data |
| 10 | 18–27 (all) | Hybrid spectrum exactly matches the established repository data |
| 11 | 20–24, 29–30 | 7/11; 25–28 outstanding |
| 14 | 26, 27, 28, 38, 39 | 5/14; 29–37 outstanding |
| 23 | 44, 45 | 2/23; 46–66 outstanding |

All recorded counts and their evidence are in [partial_scores.csv](results/partial_scores.csv).
In particular, for the first milestone:

| Common points p | Exact N_14(p) | Evidence |
|---:|---:|---|
|26|1|All draws|
|27|409223147944832|Weighted derangements|
|28|658159334825336030020572328064|Hybrid DP; mod 7 and 13; five-prime CRT arithmetic certificate|
|38|4260671198746540853546885757527114881089959295164127824|Degree-spectrum and forced-minimum-draw scalar engines match; mod 7 and 13|
|39|377362438996731353329256282026362716827887616|Hybrid DP, independent OEIS A007080 endpoint and residues|

No full a(11), a(14), or a(23) is asserted. All five n=14 results satisfy independent prime-order action congruences. For n=23, N_23(44)=1 and N_23(45)=62132127723530503553171603456 follow from the exact endpoint identities. These are individual score slices, not total league counts.

## Hybrid design

1. **Prior football enumeration:** Jehn, Habermann and Lavrov (2025) group the two fixtures between a team pair into six weighted outcomes. The baseline engine additionally memoizes sorted residual targets. The hybrid preserves those exact weights and team labels.
2. **Exact specialized cases:** all-draw and one-point-above-minimum coefficients have closed combinatorial recursions; all-decisive residual problems use only the three no-draw outcomes. A dense exact coefficient table for at most five remaining teams replaces repeated small recursive calls.
3. **Additional necessary feasibility inequalities:** per-team win ranges and suffix bounds on opponents' combined points prune impossible residual transitions without losing any valid assignment.
4. **Scalable representation:** collision-free combinadic state keys and checked multi-limb integers support the numerical range n≤23. This describes representational capacity, **not** a claim of tractable full enumeration through n=23.
5. **Independent Fourier/CRT engine:** applying the general roots-of-unity method of McKay (1983) to the league generating function provides a genuinely different coefficient evaluator. Several prime residues can be combined with the Chinese Remainder Theorem up to a rigorous sample-space bound. This implementation independently reconstructed every score coefficient through n=6; it is an oracle for smaller problems, not yet a faster solver for n=14 or n=23.
6. **Mete's contribution:** the independent n=9 candidate reported by Mete and the concept of team-permutation fixed-point tests informed the validation plan. His original calculation algorithm/code was not supplied; it is not reproduced or claimed as part of this implementation. If he supplies it, an additional independent comparison is planned.

See [formal mathematics and benchmarks](../docs/HYBRID_METHOD.md).

## Run (no automatic time limit)

C++17-compatible GCC and Python 3 standard library suffice.

```bash
g++ -O3 -DNDEBUG -std=c++17 experimental/hybrid.cpp -o hybrid
./hybrid 14 26 28
./hybrid 14 39 39
python3 experimental/verify_hybrid.py --max-n 9 --fourier-n 6
python3 experimental/check_results.py
```

### Resumable work toward n=14

Each common-score coefficient is an independent exact job. Jobs are **not** subject to an automatic time limit or automatic memo-state cap. They can take very long and consume significant memory; select a suitable machine and run one shard at a time initially. Optional `--seconds` and `--max-states` flags let a user set their own cap, if desired.

```bash
# Complete and persist each independent score slice.
python3 experimental/run_shards.py --n 14 --output-dir n14_results

# Or split the score range between separate machines / sessions.
python3 experimental/run_shards.py --n 14 --min-score 29 --max-score 30 --output-dir n14_results
python3 experimental/run_shards.py --n 14 --min-score 31 --max-score 32 --output-dir n14_results
# Repeat for remaining scores; copy the completed n14_p*.json records together.
python3 experimental/run_shards.py --n 14 --merge-only --output-dir n14_results
```

The driver writes each completed score as an exact decimal string with source SHA-256, verifies available independent congruences, and skips valid completed JSON records on restart. An interruption of an in-progress score **does not** save its internal memo table; that score restarts. The merge emits a full a(n) only after every feasible score has a complete record with the same engine hash. An optional `--jobs` greater than 1 uses more CPU/memory, which can be substantial. No cloud resources or paid services are automatically provisioned by the code.

## New: degree-spectrum verification and root-event checkpoints

The [degree-spectrum engine](degree_spectrum.cpp) groups the complete win/loss degree distributions consistent with a common score, counts labeled pair outcomes by exact remaining win and loss targets, and restores the multinomial team-label factor. It reproduces n=1–9, including every n=9 coefficient, and completes the new n=14,p=38 count. The separate scalar engine with forced draw quotas reproduced the same 55-digit coefficient, with its own source hash and raw output. This is a different parametrization of exact elimination, rather than an entirely unrelated enumeration paradigm. See [DEGREE_AND_CHECKPOINT.md](../docs/DEGREE_AND_CHECKPOINT.md) and the [p=38 certificate](results/n14_p38_degree_certificate.json).

```bash
g++ -O3 -DNDEBUG -std=c++17 experimental/degree_spectrum.cpp -o degree_spectrum
./degree_spectrum 14 38
```

For expensive interior scores, the new [root-shard driver](run_root_shards.py) saves each exact first-team outcome-multiset contribution. Even a score that has not finished can be resumed at the next unfinished root contribution; the memo within an interrupted contribution is not saved.

```bash
python3 experimental/run_root_shards.py --n 14 --score 30 --output-dir root_results
python3 experimental/run_root_shards.py --n 14 --score 30 --output-dir root_results --merge-only
```

The optimized checkpoint engine adds a collision-free dense six-team memo and exact six-team kernel. The experimental minimum-draw engine additionally forces the remaining draw quotas when the mathematical equality in the method note holds. No default time limit is imposed. Full n=14 is not yet computed.

## Numerical certification

[VALIDATION.md](../docs/VALIDATION.md) distinguishes mathematical proofs, independent algorithms, regression, and necessary congruences. The modular arithmetic backend can reconstruct a coefficient without using the multi-limb backend, using a score-specific upper bound:

```bash
python3 experimental/verify_modular.py --n 14 --score 28 --expected 658159334825336030020572328064
```

Five independent prime-modulus arithmetic executions have already reconstructed this coefficient exactly; see the [certificate](results/n14_p28_crt_certificate.json). The command performs multiple complete modular computations, potentially lengthy, without an automatic deadline. It verifies arithmetic independently, but reuses the same combinatorial recurrence. Fourier–CRT is separately implemented and genuinely algorithm-independent.

## Milestone gates

- **n=14 first:** reproduce known n≤10; finish n=11 and profile n=12–13; compute all 14 score slices for n=14; compare independent mod 7 and 13 spectra; verify the two low and high endpoints; publish exact full total only when complete.
- **Method improvement:** measure bottlenecks using common hardware, test different elimination orders and symmetry reductions, improve state storage, evaluate sparse boundary-specific recurrences and modular strategies. The general Fourier filter is exponentially large for n=14; further mathematical reduction is required.
- **Toward n=23:** progress through increasing n as computational evidence permits, with prime-order congruences at prime n and independent score-slice validations. For n=23, ensure every one of the 23 scores p=44,…,66 is computed and verified before asserting a(23). The cyclic order-23 action gives a(23)≡1 (mod 23), insufficient by itself to identify the total.

The project is open to independent researchers, including Mete, to compare algorithms and contribute reproducible results.
