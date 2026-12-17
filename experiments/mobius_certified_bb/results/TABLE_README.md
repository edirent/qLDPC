# Certified optimal BB (2BGA) codes, n ≤ 300

## Files
- `certified_table_by_group_k.csv`: one row per (group, weight, k): the best distance found in that class and how it is certified.
- `best_per_n_k.csv`: for each (weight, n, k), the best row across all groups of order n/2.

## Columns
| column | meaning |
|---|---|
| weight | check weight: 6 = (|A|,|B|) = (3,3); 7 = (3,4) |
| group, l, m | G = Z_l × Z_m with l \| m; x generates Z_l, y generates Z_m |
| n, k, d | code parameters; d is the Z-distance (equal to the X-distance for BB codes) |
| status | `certified_optimal`: every other code in the class has an explicit logical of weight ≤ d (an ISD witness), and DFS proves the listed code has exactly d. So d is the exact optimum for (group, weight, k). `optimum_upper_bound`: the optimum is proven ≤ d, but the DFS node budget (2·10⁸) was exceeded, so the listed code's exact d is not certified. |
| Q | kd²/n |
| A, B | polynomials; H_X = [A \| B], H_Z = [Bᵀ \| Aᵀ] |
| codes_with_k, connected | inequivalent codes in the class / those with a connected Tanner graph |
| k_coverage | which k were enumerated for this group |

## Scope
- Search space: every BB code with |A| = 3 and |B| ∈ {3, 4} on every abelian group Z_l × Z_m (l \| m) of order 9 to 150. Each class is enumerated up to equivalence under Aut(G) ⋉ translations, plus A↔B swap when |A| = |B|.
- Only codes with a connected Tanner graph are included.
- Weight 7, coverage gaps: groups with |G| ≥ 105 were enumerated only for k ≥ 10, and groups with 96 ≤ |G| < 105 only for k ≥ 6.

## Proof components
1. Exact k from the ideal-signature / Ann(A) compiler.
2. A Lee–Brickell ISD witness for every eliminated code.
3. Translation-symmetric DFS lower bound. It starts from left qubit 0 and from right qubit 0 (the second start only with empty left support), with min-branching and a disjoint-unsatisfied-check bound.

## Separately certified
[[288,12,22]] on Z12×Z12, with A = 1 + x^11 y + y^7 and B = 1 + x^8 y^5 + x^9 y^5 + x^4 y^9:
- DFS proves d > 21 (two workers, about 5.1·10⁹ nodes);
- an explicit weight-22 witness was verified independently.

The (Z12×Z12, w=7, k=12) class optimum is therefore 22 or 23.
