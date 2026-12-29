# Hybrid exact enumeration — mathematical design and research plan

**Status:** experimental research extension, 29 December 2026. First milestone n=14; long-term n=23. This is not a peer-reviewed result or an announcement of a complete a(14) or a(23).

## 1. Counting model

Let M=n(n−1), let Q(x,y)=(x^3+xy+y^3)^2, and define
```
F_n(x_1,...,x_n) = product_{i<j} Q(x_i,x_j).
N_n(p) = [x_1^p ... x_n^p] F_n.
a(n) = sum_{p=2(n−1)}^{3(n−1)} N_n(p).
```
The six combined outcomes and associated weights are established in Jehn, Habermann and Lavrov (2025). See [METHOD.md](METHOD.md) for the baseline recurrence and [RESEARCH_NOTE.md](RESEARCH_NOTE.md) for its proof, endpoint identities and original evidence.

## 2. Exact structural improvements

### Dense small-league coefficient tables

For m≤5, enumerate all six weighted outcomes for each unordered team pair in the residual league and accumulate their directly labeled score-vector coefficients. An entire dense table uses (6(m−1)+1)^m entries, indexed by the ordinary base-(6(m−1)+1) representation of the labeled vector. All coefficients are bounded by 3^(m(m−1))≤3^20<2^32. Therefore uint32_t table cells are sufficient. This is a separate exact base case, not a change to the count.

### Win bounds and suffix feasibility

For a residual league on m teams, team i plays l=2(m−1) fixtures. Let t_i=3w_i+d_i and w_i+d_i+l_i=l (wins, draws, losses). Then w_i≤floor(t_i/3) because d_i≥0, and w_i≥max(0,ceil((t_i−l)/2)) because l_i≥0. If S=sum t_i, exactly S−2m(m−1) fixtures are decisive, hence this is the sum of all wins. Necessary extra constraints are:
```
sum_i max(0,ceil((t_i−2(m−1))/2))
 <= S−2m(m−1)
 <= sum_i floor(t_i/3).
```
Together with the baseline subset bounds, these permit sound rejection of impossible residual states.

When a pivot with target a is removed, its opponents collectively receive B points from the pivot fixtures. Their remaining target sum is S−a−B, necessarily between 2(m−1)(m−2) and 3(m−1)(m−2). Thus B must lie in the interval
```
[S−a−3(m−1)(m−2), S−a−2(m−1)(m−2)].
```
For an exact remaining pivot-score sum, a suffix DP over the groups computes the minimum and maximum possible B. If the attainable interval fails to intersect the necessary interval, the branch contains no completion. This is a necessary bound, not a sufficient feasibility criterion. When the total S is minimal every fixture must be drawn; when maximal no fixture is drawn, so the latter case permits only outcome types (0,6), (3,3), (6,0), with the original multiplicities. The two smallest common-score cases use the exact identities in the research note.

### Integer and state capacity

For m≤10 sorted targets fit a 6-bit-per-entry packed key. For larger m the sorted vector t_0≤...≤t_(m−1) yields distinct combinadic digits b_i=t_i+i; its key is sum_i binomial(b_i,i+1). This is the rank of an m-element subset in a finite universe, so the map is injective. The number of possible ranks is at most binomial(7m−6,m); through m=23 the ranks fit unsigned 128-bit integers. An array of separately indexed hash tables distinguishes m. Group multiplicity weights use unsigned 128 bits; at most 9^(m−1) raw labeled pivot outcomes are possible, and 9^22<2^70.

All full and intermediate coefficient counts are bounded by 3^(n(n−1)). Checked multi-limb addition and multiplication support this upper bound through n=23 (less than 2^803), with 13 64-bit limbs in the widest instantiation. Smaller n use narrower sufficient types. The finite-width representation does not itself solve the exponential memory and time problem.

## 3. Independent Fourier/CRT route

McKay (1983) describes extracting symmetric generating-function coefficients by evaluating at roots of unity, grouping equal arguments, and reconstructing exact integers from modular residues. We adapt this general method to F_n. Let m=4(n−1)+1 and choose a prime q>n with q≡1 mod m; choose omega of exact multiplicative order m in the finite field F_q. For p in the feasible common-score interval, every individual exponent e lies in 0,…,6(n−1), so |e−p|<m. Root orthogonality therefore selects e=p without aliasing:
```
N_n(p) mod q =
  m^(-n) sum_(r_1,...,r_n in 0..m−1)
      F_n(omega^r_1,...,omega^r_n)
      * omega^(-p sum_i r_i)  mod q.
```
F_n is symmetric. Grouping the root assignments into multisets of indices r, with multiplicity n!/product_j c_j!, preserves the full labeled evaluation. The implementation aggregates contributions by sum_i r_i mod m, then applies the one-dimensional inverse Fourier coefficient to every feasible p. No residual target DP is invoked. Distinct primes give coprime moduli; a nonnegative coefficient bounded by 3^M is uniquely determined once their product exceeds 3^M. The driver performs this exact CRT reconstruction for small n and compares the full spectrum with the hybrid engine. This is an independent numerical method, not merely a residue check of the same recurrence.

The number of multisets is binomial(n+m−1,n). For n=14 the bound is 77413632286320; for n=23 it is 367657069544066330314650. Consequently this straightforward symmetric filter is **not** presently practical for those full counts. Its present role is independent small-n validation and an exact basis for researching stronger symmetry reductions, not a promise of speed.

### Modular arithmetic backend for the residual recurrence

A separate modular count type can evaluate the same recurrence modulo a supplied integer q in [2,2^31−1], avoiding the large-integer backend. If p=2(n−1)+k, the number of decisive fixtures is D=nk; there are at most binomial(M,D)2^D labeled assignments with that number of decisive fixtures. This is a rigorous, tighter upper bound for N_n(p). Running the modular engine for distinct primes and reconstructing by CRT until their product exceeds that bound uniquely determines the nonnegative count. This is useful to check large-integer arithmetic and parallelize by primes, but does not prove independence of the counting recurrence. See [VALIDATION.md](VALIDATION.md).

## 4. Cyclic action and independent n=14 checks

For a prime q≤n, let a permutation consist of disjoint q-cycles on the first q floor(n/q) teams, fixing the remaining teams. It acts on labeled match-result assignments. For each common score p, orbits have size 1 or q, so N_n(p) is congruent modulo q to the exact number of fixed assignments. Fixed fixtures have constant outcomes on each ordered fixture orbit and all team representatives of a vertex orbit share the same score. A distinct integer score-vector DP on those representatives gives every fixed coefficient; it neither uses the six-outcome residual engine nor the Fourier code.

For n=14, two independent permutation actions of orders 7 and 13 each have two team orbits. Their entire fixed-point spectra are fast to evaluate and imply separate residues modulo 7 and 13, equivalently a residue modulo 91 for every p. For prime n, a regular cyclic action has n−1 ordered fixture orbits corresponding to nonzero cyclic offsets; each orbit contributes either 2 points per team (draws) or 3 (two decisive choices). Thus for k=p−2(n−1):
```
N_n(p) = binomial(n−1,k)*2^k  (mod n), for prime n.
```
The sum gives a(n)≡3^(n−1) mod n. In particular a(23)≡1 mod 23. These are necessary congruences, not full decimal reconstructions. The supplied [prime_congruences.csv](../experimental/results/prime_congruences.csv) is regenerated by an independent Python program and all reported partial coefficients are checked against applicable residues.

## 5. Computational evidence and limitations

The baseline and hybrid n=9 spectra match exactly, and the hybrid n=10 spectrum likewise matches the previously published exact data. For n=1–6, an independently reconstructed Fourier/CRT spectrum matches every hybrid coefficient. Tests also compare the dense base-table and endpoint-shortcut route with a direct residual path for smaller n.

On the reported execution environment (GCC 14.2.0, Linux x86_64), individual experimental n=9 runs finished in about 4.08 s (hybrid; 62512 memo misses) and 6.22 s (baseline; 127352 stored states). The hybrid n=10 test took about 144.59 s under concurrent workloads. These timings are unpaired, machine-specific observations; the state counts measure different base cases and are not directly comparable. There is no controlled speedup claim. The n=11 full run used a temporary 180-second experimental budget and completed the low scores p=20–24 before interruption; a separate high-score run completed p=29–30. A minimally extended baseline recurrence also reproduced p=22 and p=23 (MAXN=11, 128-bit key, custom hash, original checked count arithmetic); this is a consistency comparison, **not** a distinct mathematical algorithm.

For n=14 the tested hybrid computed p=26–28 and p=39 (the latter matches external A007080). The p=28 run took about 47.90 s cumulative, the separate p=39 run about 2.20 s. All four coefficients agree with their mod-7 and mod-13 constraints. For p=28, five actual large-prime residue computations reconstruct the same exact coefficient by CRT with product exceeding the score-specific upper bound, see [certificate](../experimental/results/n14_p28_crt_certificate.json). These were the initial four score coefficients. Subsequently p=38 was computed by two exact state models, as described in [the new method](DEGREE_AND_CHECKPOINT.md); p=29–37 remain incomplete and no full a(14) is claimed. For n=23, only the two low endpoints were computed. Raw logs and evidence-by-score are in [experimental/results](../experimental/results/). Those earlier runs used deliberate exploratory test budgets; the current sharding tool defaults to no time limit per the project decision, with optional user-specified limits. The original score-sharding utility saves completed scores; the new root-shard driver separately saves each complete first-team outcome-multiset contribution. Neither saves the internal memo of an unfinished contribution. The latest changes remove default budgets and leave the counting recurrences unchanged.

## 6. Attribution and references

- Jehn, R., Habermann, K., & Lavrov, M. (2025). *Number of ways that a football league can complete with all teams having the same number of points*. arXiv:2503.14509. https://arxiv.org/abs/2503.14509
- McKay, B. D. (1983). *Applications of a technique for labelled enumeration*. Congressus Numerantium, 40, 207–221. https://users.cecs.anu.edu.au/~bdm/papers/LabelledEnumeration.pdf
- Miller, J. W., & Harrison, M. T. (2011). *Exact enumeration and sampling of matrices with specified margins*. arXiv:1104.0323. https://arxiv.org/abs/1104.0323 (related literature on grouped dynamic programming; not a direct solution to A380592).
- OEIS A380592, https://oeis.org/A380592
- OEIS A007080, https://oeis.org/A007080

Mete's reported n=9 value and the fixed-point testing idea motivated the validation, but his original algorithm was not made available. New code and documentation were developed with AI assistance. No priority, full a(14)/a(23), editorial acceptance or asymptotic optimality is asserted.
