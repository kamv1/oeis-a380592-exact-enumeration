# OEIS A380592 — Exact enumeration

An independently implemented, exact integer counting algorithm for the number of labeled double round-robin football leagues in which all teams finish with equal points (3 points for a win, 1 for a draw, 0 for a loss).

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/kamv1/oeis-a380592-exact-enumeration/blob/main/notebooks/A380592_EN.ipynb)

[Colab — Türkçe](https://colab.research.google.com/github/kamv1/oeis-a380592-exact-enumeration/blob/main/notebooks/A380592.ipynb)

**[User manual (English / Türkçe)](docs/USER_MANUAL.md)** · **[Mathematical method](docs/METHOD.md)** · **[OEIS A380592](https://oeis.org/A380592)**

## Abstract

This open computational research project derives and implements an exact integer recurrence for equal-point double round-robin leagues. It reproduces the n=1–8 benchmark terms and independently enumerates n=9 and n=10. A separate Python test validates score-subtotal sums, the all-draw and no-draw endpoints, an independently derived weighted-permutation recurrence, and cyclic group-action congruences. Results, mathematical derivations, reference data and execution records are provided for independent reproduction and critical review.

**[Scientific research note (English)](docs/RESEARCH_NOTE.md)** · **[Bilimsel özet (Türkçe)](docs/BILIMSEL_OZET_TR.md)** · **[Citation metadata](CITATION.cff)** · **[References (BibTeX)](REFERENCES.bib)**

## Research roadmap — n=14 first, then n=23

The experimental hybrid combines exact residual-score DP, weighted-permutation endpoint recurrences, stronger feasibility bounds, dense small-league coefficient tables, a separate roots-of-unity/CRT implementation and independently computed prime-order action congruences. **The first milestone is a complete a(14); the longer-term target is a(23).** The new integer and state representation can encode n≤23, but full enumeration at those sizes has not been achieved.

- [Road to n=14 → n=23: experimental code, status and instructions](experimental/README.md)
- [Hybrid mathematical methods, proofs and literature](docs/HYBRID_METHOD.md)
- [Numerical validation and certificate protocol](docs/VALIDATION.md)
- [Partial exact score results](experimental/results/partial_scores.csv) and [independent congruence table](experimental/results/prime_congruences.csv)
- [Resumable score-shard runner](experimental/run_shards.py): no automatic time or memo-state limit; optional user-selected budgets.

**Current progress:** n=11 has 7/11 exact score coefficients; n=14 has 5/14 (p=26,27,28,38,39); n=23 has two exact low-score coefficients. Full totals for these three n are not reported. Two exact state models (win-loss degree spectrum and forced-minimum-draw scalar scores) matched p=38, also passing independent mod 7 and 13 checks. [Degree-spectrum and finer checkpoint method](docs/DEGREE_AND_CHECKPOINT.md). Full n=9 and n=10 spectra were reproduced by the hybrid. For n=14, p=28, five separate modular arithmetic runs and CRT reconstructed the full coefficient exactly; [numeric certificate](experimental/results/n14_p28_crt_certificate.json). The five runs reuse the recurrence, so they are an arithmetic cross-check, not a distinct full counting algorithm.

## Exact results

| Teams | Number of equal-point outcomes |
|---:|---:|
| 1 | 1 |
| 2 | 3 |
| 3 | 27 |
| 4 | 1083 |
| 5 | 296081 |
| 6 | 696779523 |
| 7 | 16503494334993 |
| 8 | 3439079361325736243 |
| 9 | **6939097800033895442470737** |
| 10 | **121040215950296718995771508111153** |

The first eight values reproduce the existing OEIS benchmark terms. The n=9 result exactly matches the candidate reported by Mete and was independently recomputed by this implementation on 2026-12-28. The n=10 value was also independently computed; comparison with Mete's n=10 value is pending. This repository does not claim priority over other investigators or editorial acceptance of these extensions by OEIS.

A fresh verification on 29 December 2026 reproduced all ten terms and the exact score-specific counts. Observed elapsed times were 5.422 s for n=9 and 133.382 s for n=10, using GCC 14.2.0 on a virtualized x86-64 AMD EPYC environment. See [execution record](data/verification_2026-12-29.json) and [environment and protocol](docs/REPRODUCIBILITY.md). These timings are illustrative, not a controlled hardware comparison.

## Independent scientific checks

| Check | n=9 | n=10 |
|---|---:|---:|
| All-draw endpoint | 1 | 1 |
| Weighted derangements, one point above the minimum | 53231104 | 1064630304 |
| No-draw endpoint (OEIS A007080) | 17658221702361472 | 569773219836965265152 |
| Most frequent common score | 21 | 24 |
| Probability under independent equiprobable match outcomes | 3.080155688020×10⁻¹⁰ | 1.386809362872×10⁻¹¹ |

Cyclic fixed-point checks modulo 9 and 7 also pass for n=9. The independent tests use arbitrary-precision Python integers and run without the C++ engine:

```bash
python3 tests/scientific_checks.py
```

The checks support the result; congruences and endpoints alone do not prove the full count. The mathematical assumptions, proofs, literature attribution, scope and limitations are documented in the [research note](docs/RESEARCH_NOTE.md).

## Reproduce it

### Google Colab (no installation)

Open the Colab button above. Select a CPU runtime and use **Runtime → Run all**. The notebook embeds and compiles the C++17 engine, verifies n=1..8 against the reference values, then checks n=9 and computes n=10. English and Turkish notebook versions are available.

### Local command line (Python 3 + GCC/g++)

```bash
git clone https://github.com/kamv1/oeis-a380592-exact-enumeration.git
cd oeis-a380592-exact-enumeration
python3 verify.py --max-n 9
python3 verify.py --max-n 10 --output verification.json
```

For a fast check:
```bash
python3 verify.py --max-n 4
```
For n=10 only:
```bash
python3 verify.py --min-n 10 --max-n 10
```

The test driver uses Python's arbitrary-precision integers to parse and check all results. For n<=4 it additionally enumerates every labeled match outcome directly in Python. It checks the exact common-score subtotals for n=9 and n=10 against the supplied data.

### Compile the C++ source directly

```bash
g++ -O3 -DNDEBUG -std=c++17 src/a380592.cpp -o a380592
./a380592 9
./a380592 10
./a380592 9 21 21   # just the case where all nine teams finish on 21 points
```

The final output line is `TOTAL <exact integer>`; the program also prints one count for every feasible common score.

## Repository contents

| Path | Purpose |
|---|---|
| `src/a380592.cpp` | C++ exact residual-score dynamic programming engine |
| `verify.py` | Python build, brute-force checks and exact result validation |
| `notebooks/A380592_EN.ipynb` / `notebooks/A380592.ipynb` | English / Turkish standalone Colab notebooks with embedded C++ |
| `data/terms.csv` | All ten term values as decimal strings |
| `data/by_score.csv` | Exact score-specific subtotals for n=9,10 |
| `docs/USER_MANUAL.md` | Usage instructions, in English and Turkish |
| `docs/METHOD.md` | Counting recurrence and correctness rationale |
| `docs/RESEARCH_NOTE.md` | Research question, mathematical proofs, results and limitations |
| `docs/BILIMSEL_OZET_TR.md` | Turkish scientific summary |
| `docs/REPRODUCIBILITY.md` | Build environment, verification protocol and evidence |
| `tests/scientific_checks.py` | Independent mathematical cross-checks |
| `data/verification_2026-12-29.json` | Fresh computation record, with source hash and timings |
| `CITATION.cff` / `REFERENCES.bib` | Scholarly citation and bibliography metadata |

## Scope and reproducibility

- Commercial APIs, GPU resources and external Python libraries are not required.
- Match results are labeled by teams and home/away fixtures; six combined outcomes retain their correct multiplicities.
- All counts are exact; no probabilistic approximation is used.
- The current engine supports n=1..10. It uses checked unsigned 128-bit arithmetic and stops on overflow rather than silently truncating. Intermediate arithmetic and encoding would need review before supporting larger n.
- The method's research novelty is not established; comparative study and independent peer review are encouraged.

## Credits and references

- Rüdiger Jehn, Kester Habermann, Misha Lavrov (2025), *Number of ways that a football league can complete with all teams having the same number of points*, [arXiv:2503.14509](https://arxiv.org/abs/2503.14509).
- [OEIS A380592](https://oeis.org/A380592), prior benchmark sequence and problem statement.
- [OEIS A007080](https://oeis.org/A007080), independent labeled balanced digraph endpoint.
- Mete, for reporting the candidate n=9 value that motivated this verification. His original algorithm is not included or claimed as the work of this project.
- This independent implementation, notebook, and documentation were developed with AI assistance.

If you reproduce the results, find an issue, or have a faster method, please open a GitHub issue or pull request including your compiler version, platform, command, and exact result.

## License

The original implementation and documentation in this repository are distributed under the [MIT License](LICENSE). Referenced papers and third-party materials retain their own rights.
