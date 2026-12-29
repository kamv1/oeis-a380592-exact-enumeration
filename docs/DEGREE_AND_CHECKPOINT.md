# Degree-spectrum enumeration and finer-grained checkpoints

## An exact alternative state model

Set L=2(n-1) and k=p-L. If team i has wins w_i, losses l_i and draws d_i, its score is 3 w_i+d_i=p, and its fixture count is w_i+l_i+d_i=L. Consequently

    l_i=2w_i-k, d_i=p-3w_i,
    ceil(k/2) <= w_i <= floor(p/3).

Exactly D=nk fixtures are decisive, so sum_i w_i=D. Enumerate every feasible multiset of the n wins targets with sum D. Since team relabeling preserves the count, multiply the coefficient for one ordered representative by its multinomial number of distinct labelings. Different win-degree vectors are disjoint.

For fixed wins and losses, each unordered pair admits six grouped outcomes (the same two-fixture model as the original problem): two wins by either team, a split, one win and one draw in either direction, or two draws. Their weights are respectively 1,1,2,2,2,1. Each transition subtracts its exact win and loss degrees, and uses the grouped multinomial multiplicity for equal opponent targets. The state consists of the sorted residual (wins, losses) pairs: both team relabeling and reversing all decisive results preserve the count. Pivot elimination and a two-dimensional suffix reachability test require exact wins and losses for the pivot. Dense directly-labeled coefficients for up to four teams provide the base case.

For a remaining league with m teams, residual d_i=2(m-1)-w_i-l_i must be nonnegative, sum w_i=sum l_i, and no team's combined decisive degree can exceed the total decisive fixture count (no self matches). The draw multigraph has at most two edges per unordered pair, so for its k largest degrees a necessary bound is sum_{i<=k} d_i <= 2k(k-1)+sum_{i>k} min(d_i,2k). These prunings remove only impossible states. All arithmetic is exact, and five 64-bit limbs cover 3^182, the full outcome bound for n<=14.

## Special n=14, p=38

All teams have 26 fixtures. Here k=12, each w_i<=floor(38/3)=12, and sum w_i=14*12. Hence every team has exactly 12 wins, 12 losses and two draws. There is only one win-degree multiset. The degree-spectrum engine completed this coefficient:

    4260671198746540853546885757527114881089959295164127824

Its residues are 4 modulo 7 and 0 modulo 13, matching the independent fixture-orbit computation. Its bound is binomial(182,168)*2^168, because exactly 168 fixtures are decisive. A separate optimized scalar-score computation with forced draw quotas reproduced all 55 digits. Both source hashes and raw outputs are in [the certificate](../experimental/results/n14_p38_degree_certificate.json). The method reproduces the known totals n=1–9 and all n=9 score subtotals. This result is **one exact score coefficient**, not the full a(14); there remain nine other score coefficients. The degree-spectrum state is different from the scalar-score state, but both employ mathematically related grouped team elimination.

## Forced minimum-draw optimization

At any scalar residual state with targets t_i, each draw degree is congruent to t_i modulo 3 and must be at least t_i mod 3. If S=sum t_i and M=m(m-1), the residual number of draws is 3M-S. Therefore, when sum_i(t_i mod 3)=2(3M-S), every residual draw degree is forced to equal its minimum t_i mod 3. The optimized engine may then reject pair outcomes exceeding a team's draw quota and use two-dimensional suffix reachability for the pivot's exact score and exact draw count. When equality does not hold, it retains the general scalar recurrence. This is an exact pruning criterion, not an assumption that all leagues have few draws.

## Finer restart granularity

Previously only complete score coefficients could be saved. The root-shard driver independently enumerates all six-outcome multiplicity vectors for the first labeled team's fixtures. A plan entry has counts c_o with sum c_o=n-1 and sum c_o A_o=p. It has weight (n-1)!/(product c_o!) times product W_o^c_o. The residual opponent scores are p-B_o repeated c_o times. A complete branch contribution is its residual coefficient times that weight. Distinct root patterns partition all outcomes; a score total is valid only when every planned branch is present.

Each branch file contains n,p, its six multiplicities, exact count, source SHA-256 and weight. The driver independently reconstructs the plan, rejects incompatible records, checks that every branch is divisible by its known weight and is bounded by the residual number of potential assignments, and atomically writes each result plus summary. An optional externally supplied binary must actually correspond to the named source; the default compiles the current source. Source hashes are reproducibility identifiers, not remote attestation. Shards can be transferred between computers with the same version; concurrent writes to the same score directory should be avoided. An interrupted in-progress branch restarts; completed branches are skipped. There is no automatic time limit. At n=8,p=18 a 46-branch run reconstructed 1539621478666647502. The original verified hybrid engine remains unchanged.

The optimized checkpoint engine uses a collision-free combinadic rank for exact six-team coefficient memoization, and directly accumulates into the previously validated five-team dense coefficient table. Its six-team exact subcounts are bounded by 3^30 < 2^48. Its n=9 verification matches the complete prior spectrum. The minimum-draw variant also reproduces the n=9 spectrum and the n=14,p=38 coefficient. See the raw execution records for empirical observations; elapsed time under concurrent load is not a controlled benchmark.
