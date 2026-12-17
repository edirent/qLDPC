# Mobius: certified-optimal bivariate-bicycle (2BGA) codes for n ≤ 300

This folder contains the code and data for an exhaustive, certificate-producing search over
bivariate-bicycle / two-block group-algebra codes on abelian groups **G = Z_l × Z_m** (with l | m)
of order 9 to 150, i.e. **n = 2|G| ≤ 300**. Two check-weight classes are covered:

| weight | A | B |
|---|---|---|
| 6 | 3 terms | 3 terms |
| 7 | 3 terms | 4 terms |

The code uses H_X = [A | B] and H_Z = [Bᵀ | Aᵀ], where x generates Z_l and y generates Z_m.

## Main results

All files are under `results/`:
- `certified_table_by_group_k.csv`: one row per (group, weight, k). It gives the best distance in that class and its status: `certified_optimal`, or `optimum_upper_bound` when the DFS budget ran out.
- `best_per_n_k.csv`: the best row across all groups for each (weight, n, k).
- `TABLE_README.md`: the columns and exactly what each certificate claims.

| | weight 6 | weight 7 |
|---|---|---|
| groups | 221 (all k) | 221: 131 with all k, 26 with k ≥ 6 only, 64 with k ≥ 10 only |
| inequivalent codes enumerated | 1.26 M | 92.5 M |
| (group, k) classes containing a connected code | 259 | 688 |
| classes with a certified exact optimum | 215 | 642 |

### Weight 6

The published optimal weight-6 generalized toric / BB codes (Liang et al., arXiv:2503.03827) are
**proved optimal** within their (group, k) class. Examples: [[254,14,16]], [[294,10,20]],
[[288,12,18]], [[248,10,18]], [[210,10,16]], [[270,8,20]], [[216,8,18]], [[144,12,12]].
For instance, the Gross code is optimal among all weight-6 BB codes on Z6×Z12 with k = 12.

### Weight 7

Each code below has an exact distance and is certified optimal in its (group, k) class:

| code | kd²/n | group | A | B |
|---|---|---|---|---|
| [[294,18,19]] | 22.10 | Z7×Z21 | 1 + y³ + x | 1 + y² + xy⁵ + x²y¹⁹ |
| [[240,16,18]] | 21.60 | Z2×Z60 | 1 + y + xy⁴ | 1 + y⁵ + xy⁴³ + xy⁵⁴ |
| [[224,18,16]] | 20.57 | Z4×Z28 | 1 + y + xy³ | 1 + y³ + y²¹ + xy¹⁷ |
| [[252,16,18]] | 20.57 | Z126 | 1 + y + y⁸ | 1 + y¹⁰ + y⁴² + y⁶¹ |
| [[292,18,18]] | 19.97 | Z146 | 1 + y + y⁹ | 1 + y⁴ + y³⁸ + y¹²⁷ |
| [[210,12,18]] | 18.51 | Z105 | 1 + y³ + y¹⁵ | 1 + y + y⁵⁰ + y⁶⁶ |

These six were re-verified along an independent path (`verify_top.py`):
- k recomputed with pure-Python GF(2) ranks;
- an explicit witness checked to satisfy H_X·z = 0 with z ∉ rowspace(H_Z);
- the lower bound d > d − 1 re-proved with the standalone `dfs2`.

[[288,12,22]] on Z12×Z12, with A = 1 + x¹¹y + y⁷ and B = 1 + x⁸y⁵ + x⁹y⁵ + x⁴y⁹, has **d = 22**:
- `dfs2` proves d > 21 using 2 workers and about 5.1·10⁹ nodes (`results/certificates/d22_w*.txt`);
- the weight-22 witness is in `results/certificates/witness288.txt`.

For comparison, the only exact weight-7 benchmark we found is [[288,16,18]] (kd²/n = 18) from
arXiv:2608.08996. Weight-8 codes in the literature reach higher kd²/n. The codes above matter only
under a check-weight ≤ 7 constraint, and the literature check is not exhaustive.

## Method

1. **k from local data.** F₂[G] splits over the Frobenius orbits O of the odd part Q of G. Each
   component is the local ring K_O[s,t]/(s^{2^a}, t^{2^b}), where 2^a and 2^b are the 2-parts of l and m. Group algebras are
   Gorenstein, so rank H_X = rank H_Z and

   k = 2 Σ_O |O| · dim K_O[s,t]/(s^{2^a}, t^{2^b}, A_O, B_O).

   The global form k = 2·dim R/(A,B) is known (Liang et al.). What is new here is the orbit-wise
   decomposition and the local multiplicities: `even.py` and `kcompiler.py`. `kcompiler.py` turns
   each polynomial into a tuple of principal-ideal classes, so k becomes a table lookup. This
   gives the exact k-census of all 1.03·10⁸ pairs on Z12×Z12 in 1.4 s.
2. **Equivalence reduction** (`groups.py`). A is reduced to orbit representatives under
   Aut(G) ⋉ translations. For example, Z12×Z12 has 26 orbits out of 10153 trinomials. B is
   restricted to its translation-canonical form, and for weight 6 to orbit id(B) ≥ orbit id(A),
   which handles the A↔B swap.
3. **Fast k inside the engine** (`exh.c`). For fixed A, k = 2·dim(Ann(A) ∩ Ann(B)). If A is a unit,
   the whole A row is skipped.
4. **Upper-bound witnesses.** A Lee–Brickell ISD escalates through 20, 200 and 3000 iterations.
   Any logical operator it finds with weight ≤ the current best proves that code cannot win.
5. **Exact lower bounds** (`dfs2.c`, also embedded in `exh.c`). This is a translation-symmetric
   DFS over unsatisfied checks:
   - start 1 fixes left qubit 0;
   - start 2 fixes right qubit 0 and searches only logicals with an empty left part;
   - it always branches on the check with the fewest free qubits;
   - it prunes with the larger of ⌈unsat/colweight⌉ and a greedy disjoint-unsatisfied-check bound.

   Completeness: along a minimum-weight logical z, the syndrome cannot vanish before the search
   reaches z, since otherwise z would split into a lighter logical plus a stabilizer. So exhausting
   depth w proves d > w. The tree can be split across workers (`./dfs2 wid nw`).

   A similar bit-mask DFS certifier is described in arXiv:2609.06572. Cross-validation against ISD
   on 850 random codes found 0 inconsistencies (`xval.py`).
6. **The optimality argument.** Every eliminated code has a witness of weight ≤ the best value at
   the time it was eliminated, which is ≤ the final best. Every new best is certified by DFS before
   it is accepted. If DFS runs out of budget, the class is reported as `optimum_upper_bound`:
   the optimum is proven ≤ d, but the listed code's exact d is not certified.

## Reproduce

```bash
make                                  # builds exh, dfs2, bbeval, bbeval2, wit, isd
python3 runexh.py 6 12 3              # one group, Z6xZ12, weight 6 (last arg = |B|: 3 or 4)
python3 sweep.py 3 9 150 w6.jsonl 0 1 # full weight-6 sweep (about 1.5 h on 2 cores)
python3 sweep3.py 0 2 w7e.jsonl       # weight-7 sweep, part 0 of 2 (skips groups already in w7*.jsonl)
RAW=results/raw OUT=results python3 final.py   # rebuild the CSV tables from the raw JSONL
echo "12 12 3 4 0 0 11 1 0 7 0 0 8 5 9 5 4 9 21" | ./dfs2 0 2   # worker 0 of 2 for the d>21 proof
```

`runexh.py` takes `l m |B|` with `l | m`. Set `KMIN=k` to skip classes with smaller k. Set
`EXH=path` to choose the engine binary.

The weight-7 sweep ran in stages, with the files `w7a`–`w7f`. Stages a and b used
`legacy/exh_v1.c`; later stages used `legacy/exh_v2.c` and then the current `exh.c`, which adds ISD
escalation, a `kmin` filter and skipping DFS after a budget failure. The certification logic is the
same in all three versions.

## Exploratory and negative results (kept for transparency)

- **ATG-style arithmetic uncertainty bound** (`unc_lattice.py`, `bnd.py`, `lift.py`): the bound
  wt ≥ (M/|G|)·2^{2V/M} is valid but certifies at most d ≥ 3.3 on the Gross code and d ≥ 6.7 on
  [[288,12,18]]. It is useless as a distance certificate.
- **2-adic determinant bound on k** (`atg_bound.py`): nearly tight on odd lattices, which are
  unramified, and loose on even lattices, which are ramified.
- **Geometric (placed-tensor) price as a distance predictor** (`price.py`): Spearman correlation
  0.09 at k = 12 and −0.52 at k = 16 on Z6×Z12. It is not a predictor.
- **Ideal signatures as a distance predictor** (`sigd.py`): they explain about 3% of the variance of d.
- **Admissibility predicts E[k] without elimination** (`adm.py`, `predict_even.py`, `test_exact.py`):
  this one held up, and it is the basis of `kcompiler.py`.
- Early random and directed searches: `search.py`, `search2.py`, `verify.py`,
  `results/explorations/`.

## Caveats

- "Certified optimal" applies only to connected Tanner graphs, the given group Z_l × Z_m, and
  |A| = 3 with |B| ∈ {3, 4}.
- The weight-7 k-coverage gaps are listed above. The k < 10 columns for |G| ≥ 105 were not
  enumerated.
- Distances are Z-distances; for BB codes d_X = d_Z.
- Novelty versus the full literature has not been established.
