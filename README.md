# OEIS A380592 — Exact enumeration

An independently implemented, exact integer counting algorithm for the number of labeled double round-robin football leagues in which all teams finish with equal points (3 points for a win, 1 for a draw, 0 for a loss).

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/kamv1/oeis-a380592-exact-enumeration/blob/main/notebooks/A380592_EN.ipynb)

[Colab — Türkçe](https://colab.research.google.com/github/kamv1/oeis-a380592-exact-enumeration/blob/main/notebooks/A380592.ipynb)

**[User manual (English / Türkçe)](docs/USER_MANUAL.md)** · **[Mathematical method](docs/METHOD.md)** · **[OEIS A380592](https://oeis.org/A380592)**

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

Initial observed CPU timings: approximately 7.02 s for n=9 and 111.88 s for n=10. These are indicative, machine-specific runs, not controlled hardware benchmarks.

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

## Scope and reproducibility

- Commercial APIs, GPU resources and external Python libraries are not required.
- Match results are labeled by teams and home/away fixtures; six combined outcomes retain their correct multiplicities.
- All counts are exact; no probabilistic approximation is used.
- The current engine supports n=1..10. It uses checked unsigned 128-bit arithmetic and stops on overflow rather than silently truncating. Intermediate arithmetic and encoding would need review before supporting larger n.
- The method's research novelty is not established; comparative study and independent peer review are encouraged.

## Credits and references

- Rüdiger Jehn, Kester Habermann, Misha Lavrov (2025), *Number of ways that a football league can complete with all teams having the same number of points*, [arXiv:2503.14509](https://arxiv.org/abs/2503.14509).
- [OEIS A380592](https://oeis.org/A380592), prior benchmark sequence and problem statement.
- Mete, for reporting the candidate n=9 value that motivated this verification. His original algorithm is not included or claimed as the work of this project.
- This independent implementation, notebook, and documentation were developed with AI assistance.

If you reproduce the results, find an issue, or have a faster method, please open a GitHub issue or pull request including your compiler version, platform, command, and exact result.

## License

The original implementation and documentation in this repository are distributed under the [MIT License](LICENSE). Referenced papers and third-party materials retain their own rights.
