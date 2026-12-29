# Exact enumeration of equal-point double round-robin football leagues

**Computational research note — 29 December 2026**  
**Status:** reproducible software and mathematical derivations; not a refereed paper or an OEIS editorial decision.

## Abstract

We investigate the number of distinct match-result assignments in a labeled double round-robin football league for which all teams finish with identical points, under the 3–1–0 scoring system (OEIS A380592). Using a weighted multivariate generating function, we derive an exact residual-score recurrence. Its implementation exploits permutation invariance, multinomial grouping of equal residual targets, memoization and necessary subset bounds. The implementation reproduces the eight benchmark terms reported in the 2025 study by Jehn, Habermann and Lavrov and independently computes a(9) = 6939097800033895442470737 and a(10) = 121040215950296718995771508111153. A separate Python implementation checks small complete enumerations; a further independent test derives two endpoint identities, a weighted-derangement identity one point above the minimum common score, and group-action congruences. All counts are integer-exact. We supply source code, score-level data, reproducible notebooks and verification tests, while distinguishing computational evidence from external confirmation and priority.

**Keywords:** enumerative combinatorics; football score tables; double round-robin tournaments; generating functions; dynamic programming; graph enumeration; reproducible research; OEIS A380592.

## 1. Research question and relation to prior work

For each integer n ≥ 1, how many ways can the results of a league of n distinct teams be assigned so that each team's final point total is identical? Fixtures are distinct: matches i at home against j and j at home against i are separate. Scores of individual goals, league standings with tie-breakers, chronology and team strengths are outside the model.

Jehn, Habermann and Lavrov (2025), arXiv:2503.14509, describe the problem and a symmetry-based algorithm reaching n=8. In particular, their Sections 3.1–3.2 already combine home and away results into six weighted outcomes and reduce repeated permutations of the first team's results. We adopt those established observations, rather than claiming them as novel. Our implementation recursively uses canonical sorted residual targets for every remaining subproblem and memoizes exact counts; the contribution here is a public, auditable computation and its associated validation data. No claim is made that these techniques are unprecedented or asymptotically optimal.

The candidate n=9 count reported by Mete motivated this independent calculation; the result agrees exactly. His original algorithm is not reproduced here. No comparison with his n=10 result has yet been made.

## 2. Mathematical model

There are M = n(n−1) scheduled games. An outcome of each game contributes (3,0), (1,1), or (0,3) points to the home and away teams. The sample space has cardinality 3^M. Write N_n(p) for the number of assignments with every team finishing on p points.

For every unordered pair i < j the two games contribute the polynomial

$$
Q(x_i,x_j)=(x_i^3+x_ix_j+x_j^3)^2.
$$

The target count is

$$
N_n(p)=[x_1^p\cdots x_n^p]\prod_{1\le i<j\le n}Q(x_i,x_j),\qquad
a(n)=\sum_{p=2(n-1)}^{3(n-1)}N_n(p).
$$

**Proposition 1 (score bounds and number of draws).** If all teams finish on p points, then 2(n−1) ≤ p ≤ 3(n−1), and the number D of drawn fixtures is exactly n(3(n−1)−p).

*Proof.* Each drawn match contributes two league points, each decisive match three. The total league points equal 3M−D = np, with 0 ≤ D ≤ M. Rearrangement gives both statements. In particular, the number of decisive games is n(p−2(n−1)). ∎

## 3. Algorithm and correctness

Let F(t) count assignments of matches among m remaining labeled teams with specified residual scores t. The empty single-team completion has count 1 if its target is zero, and 0 otherwise. For a pivot team, let (a_j,b_j,w_j) be the six possible combined score pairs with multiplicities (see [METHOD.md](METHOD.md)) for the match pair against each opponent. Then

$$
F(t_1,\ldots,t_m)=
\sum_{\sum_{j=2}^m a_j=t_1}
\left(\prod_{j=2}^m w_j\right)
F(t_2-b_2,\ldots,t_m-b_m).
$$

Negative residuals or other impossible targets have count zero. The recurrence is exact by partitioning labeled assignments according to all pivot fixtures. Removing the pivot leaves precisely one smaller subproblem. The base cases and this partition give an induction proof of correctness.

**Canonical memoization.** Relabeling the remaining teams induces a bijection of completions, so F(t)=F(sort(t)). This changes the representation of a subproblem, not the labeling of the counted leagues. For c opponents with the same target, a multiset of six outcome types with counts k_1,…,k_6 has multiplicity c!/(∏k_i!), times ∏w_i^{k_i}; this restores the labeled count. The implementation caches these transitions and selects an extreme pivot to reduce the branching. See [METHOD.md](METHOD.md) for the subset feasibility inequalities and pruning rationale.

**Complexity and precision.** With m teams, every residual is in 0,…,6(m−1); there are at most binomial(7m−6,m) sorted target states at size m, by the number of multisets. Per state, there are at most 6^(m−1) distinct assignments of combined outcome types, before grouping and pruning. This is a loose combinatorial bound, not a measured running time or a claim of a tight complexity class. The implementation represents sorted scores by fixed-width 6-bit fields with a separate cache for each m. For n≤10 these fit within a 64-bit key. The count arithmetic uses checked unsigned 128-bit integers; the local group weights fit within the implemented smaller integer types for n≤10 (the number of raw pivot outcomes is at most 9^9). Overflow terminates the program rather than returning a truncated count. Larger n requires new encoding and arithmetic validation.

## 4. Independent combinatorial cross-checks

The following identities can be evaluated independently of the residual-score engine. The checks test necessary consequences of the model; they do not on their own establish all intermediate score subtotals.

### 4.1 All-draw endpoint

By Proposition 1, p=2(n−1) requires D=M. Hence N_n(2(n−1))=1.

### 4.2 One point above the minimum: weighted derangements

Suppose n≥2 and p=2(n−1)+1. Relative to the all-draw baseline, every win adds two points and every loss removes one. For each team i, 2w_i−l_i=1, so w_i≥1. There are exactly n decisive games by Proposition 1; thus the sum of wins is n and every team has exactly one win and one loss. The directed winner-to-loser edges form a permutation of the n labels with no fixed points (a derangement). For a cycle of length k≥3 the k edges can independently choose either of the two scheduled fixtures, giving weight 2^k. A cycle of length 2 has two possible opposite-winner assignments across its two fixtures, giving weight 2, not 4.

Let B_0=1, B_1=0 and g_2=2, g_k=2^k for k≥3. Selecting the cycle containing a specified vertex gives the exact recurrence

$$
B_n=\sum_{k=2}^n \binom{n-1}{k-1}(k-1)!\,g_k\, B_{n-k}.
$$

Consequently N_n(2(n−1)+1)=B_n. This recurrence involves only smaller weighted-permutation counts and is independent of the league residual DP. It gives B_9=53231104 and B_10=1064630304, both equal to the published subtotals.

### 4.3 No-draw endpoint: labeled balanced digraphs

At p=3(n−1) there are no draws. Start with the reference assignment in which every home team wins. Form a directed arc i→j whenever the fixture with i at home to j instead ends in an away win. Each switched game subtracts one win from i and adds one to j. Each team finishes with n−1 wins exactly when its indegree equals its outdegree. This is a bijection to labeled balanced directed graphs without loops or parallel arcs (opposite arcs and disconnected graphs allowed), enumerated by [OEIS A007080](https://oeis.org/A007080). The no-draw connection also appears in the prior literature. The resulting endpoint checks are:

| n | N_n(3(n−1)) | OEIS A007080 |
|---:|---:|---:|
|9|17658221702361472|17658221702361472|
|10|569773219836965265152|569773219836965265152|

### 4.4 Group-action congruences

Let X be the set of equal-score assignments. Relabeling the teams gives a group action on X and preserves the home/away order of each fixture. If τ generates a cyclic group of order q^k with q prime, each orbit size is a divisor of q^k. The orbits shorter than q^k are exactly those fixed pointwise by the order-q subgroup generated by τ^(q^(k−1)). Summing orbit cardinalities yields

$$
|X|\equiv|\operatorname{Fix}(\tau^{q^{k-1}})|\pmod{q^k}.
$$

For n=9 we independently count the fixed leagues by partitioning the *ordered fixtures* into permutation orbits. A fixed assignment must have the same outcome throughout a fixture orbit. Its contribution is tracked for one representative per team orbit using arbitrary-precision Python integers. For τ=(1 2 3 4 5 6 7 8 9) the order-three element τ^3 fixes 925386741 equal-score assignments, which is 0 modulo 9. For σ=(1 2 3 4 5 6 7) fixing teams 8 and 9, the fixed count is 1305, which is 3 modulo 7. The computed a(9) has these residues. Both checks are executed by [tests/scientific_checks.py](../tests/scientific_checks.py), which does not call the C++ engine. These congruences are necessary, not sufficient: infinitely many integers share these residues.

## 5. Results and interpretation

| n | Exact a(n) | Evidence |
|---:|---:|---|
|1|1|Benchmark|
|2|3|Benchmark|
|3|27|Benchmark|
|4|1083|Benchmark|
|5|296081|Benchmark|
|6|696779523|Benchmark|
|7|16503494334993|Benchmark|
|8|3439079361325736243|Benchmark|
|9|6939097800033895442470737|Independent computation; matches Mete's reported value|
|10|121040215950296718995771508111153|Independent computation; external comparison pending|

The complete score-specific counts for n=9 and n=10 are [available as CSV](../data/by_score.csv). Each table sums exactly to a(n). For the hypothetical model in which every fixture independently has three equiprobable outcomes, the chance of equal points is a(n)/3^[n(n−1)]. Its approximate values are 3.080155688020×10^−10 for n=9 and 1.386809362872×10^−11 for n=10. Among equal-point outcomes, the most frequent common point total is p=21 for n=9 (78.50952033% of such assignments) and p=24 for n=10 (81.42314734%). These percentages characterize a uniform combinatorial sample space, not observed football probabilities or a prediction about team performance. No asymptotic growth law is inferred from two additional finite terms.

## 6. Reproducibility and evidence hierarchy

1. **Exactness:** the generating function, recurrence, symmetry multiplicities and necessary pruning bounds justify the counting algorithm mathematically.
2. **Regression:** verify the known n=1,…,8 terms; independently enumerate every ordered fixture assignment for n≤4 in Python.
3. **Reproduction:** rebuild the C++ implementation and compute each requested term from scratch; compare with the exact totals and score-level data.
4. **Independent invariants:** evaluate the all-draw and no-draw endpoints, weighted derangements, and fixed-point congruences with a separate implementation.
5. **External verification:** independent methods, code review and third-party reproductions are encouraged, especially for n=10.

Commands (from the repository root):

```bash
python3 verify.py --max-n 10 --output verification.json
python3 tests/scientific_checks.py
```

The first command compiles the engine using GCC-compatible C++17 flags and emits JSON counts as strings with source SHA-256 and elapsed seconds. The second needs only Python's standard library and validates the stored data independently of the engine. Continuous integration runs the short verification and scientific checks on changes; the longer n=10 computation is available as a manual workflow option. The public notebooks provide an additional execution environment, not a separate algorithm. See [user manual](USER_MANUAL.md).

## 7. Limitations and future directions

- Large exact integers, exponential branching, memory growth and fixed-width state representation limit the current implementation to n≤10.
- Endpoint identities, modular checks, and plausible magnitude alone cannot prove the full decimal expansion. Re-running the same algorithm tests reproducibility, not algorithmic independence; a distinct full enumeration would provide stronger corroboration.
- Hardware timings are machine-specific; no controlled comparison with the 2025 Julia implementation or other methods has been performed.
- The terms reported here are computational research results. OEIS editorial acceptance, priority and peer review are separate issues and are not asserted.
- Future work: independent coefficient extraction or arbitrary-precision modular reconstruction, comparative profiling on identical hardware, and methods to extend the feasible team count.

## 8. Attribution, availability and references

The candidate a(9) was reported by Mete. This project implements its own verification and does not publish his unpublished method. Software, data and documentation are openly available under the repository license; the implementation and documentation were prepared with AI assistance. Contributions and independent reproducibility reports are welcome. For citation metadata see [CITATION.cff](../CITATION.cff).

1. Jehn, R., Habermann, K., & Lavrov, M. (2025). *Number of ways that a football league can complete with all teams having the same number of points*. arXiv:2503.14509. https://arxiv.org/abs/2503.14509
2. OEIS Foundation Inc. *The On-Line Encyclopedia of Integer Sequences*, A380592. https://oeis.org/A380592
3. OEIS Foundation Inc. *The On-Line Encyclopedia of Integer Sequences*, A007080 (labeled Eulerian digraphs). https://oeis.org/A007080

Reference entries were consulted for the model, prior computation and the graph-count endpoint. The proof of the weighted-derangement recurrence above is included as a cross-check; no priority is claimed for that identity.
