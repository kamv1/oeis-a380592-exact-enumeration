# Exact enumeration: method and correctness

Let n be the number of labeled teams. Each team meets every other team twice (ordered home/away fixtures), and each match has three outcomes with point pairs (3,0), (1,1), (0,3).

The combined pair polynomial is

```
Q(x,y) = (x^3 + xy + y^3)^2
       = x^6 + 2x^4 y + x^2 y^2 + 2x^3 y^3 + 2x y^4 + y^6.
```

The six possible two-match score pairs (a,b), with labeled outcome multiplicities w, are:

| a | b | w |
|---:|---:|---:|
|0|6|1|
|1|4|2|
|2|2|1|
|3|3|2|
|4|1|2|
|6|0|1|

Each product monomial has coefficient equal to the number of labeled match-result assignments producing that score vector. Thus the desired answer is the sum of diagonal coefficients of the product of Q over all unordered pairs, for common score p in 2(n-1)..3(n-1). The bounds follow from the total points allocated per match (2 or 3).

## Residual-score recurrence

Let F(t) count completions among m labeled teams with prescribed residual points t=(t1,...,tm). Select a pivot team 1 and enumerate the six combined outcomes against each other team. Keep only choices whose pivot scores sum to t1. The other teams' residual scores become t_j-b_j. Then

```
F(t1,...,tm) = sum [ product_j w(a_j,b_j) * F(t2-b2,...,tm-bm) ]
```

where the sum is over choices with sum_j a_j=t1. Base case: F(t1)=1 if t1=0, else 0.

Each possible labeled league has exactly one set of combined outcomes at the pivot, and exactly one completion for the remaining teams. The group multiplicities count the original ordered fixture outcomes. This partitions all valid scenarios disjointly and proves the recurrence by induction on m.

## Symmetry, grouping and pruning

Permuting labels of the remaining teams gives a bijection of their completions. Therefore sorted target vectors may be memoized. A run caches states across all common scores for a fixed n. For c remaining teams with equal residual target, enumerate outcome multiplicities k_i, rather than every ordering. Their number of distinct assignments to those labeled teams is c!/(product_i k_i!), multiplied by the product of outcome weights w_i^k_i. The resulting remaining residual vector is sorted for the recursive call.

A necessary bound for any k-team subset is that its combined target is at least 2k(k-1) (minimum points awarded in its internal matches) and at most 3k(k-1)+6k(m-k) (maximum points from internal and cross-subset fixtures). Testing the k smallest and largest residual targets covers the extreme subsets. All pruning is based on necessary conditions, so it cannot suppress any valid completion.

## Numerical exactness

All intermediate counts use unsigned 128-bit integer arithmetic with checked addition and multiplication. The memo key encodes residual scores in 6 bits each; the supported range is n<=10. Local transition weights fit in the specified integer types for that supported range. A checked arithmetic overflow terminates with an error; no floating-point number is used for counts. The separate Python verification driver parses exact unbounded integers.

## Reproduction and limitations

The known first eight terms are reproduced; the Python reference independently enumerates all outcomes for n<=4. The n=9 and n=10 counts can be compared to the included exact per-score data. This is a reproducible computation, not a claim that the algorithm is asymptotically optimal or unprecedented. The originally published method and independent implementations should be compared on common hardware before making performance or novelty claims.

References: [OEIS A380592](https://oeis.org/A380592); [Jehn, Habermann & Lavrov (2025), arXiv:2503.14509](https://arxiv.org/abs/2503.14509).
