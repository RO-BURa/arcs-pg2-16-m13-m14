# Two arc bounds in PG(2,16): m₁₃(2,16) = 195 and m₁₄(2,16) ≤ 213

Calculations and writing were done with the help of AI Assistant (2026-12-29). Korean version: [README.ko.md](README.ko.md). The full argument is in [PROOF.md](PROOF.md).

m_r(2,q) is the largest number of points in the projective plane PG(2,q) with at most r points on every line. In Simeon Ball's table of bounds (updated 2026-12-14, read on 2026-12-29) the entries for q = 16 include m₁₃ = 195–199 and m₁₄ = 210–214.

| Value | Statement proved | Equivalent |
|---|---|---|
| **m₁₃(2,16) = 195** | PG(2,16) has no 4-fold blocking set of 77 points (hence none of 74, 75, 76) | no (196,13)-arc; no linear [196,3,183]₁₆ code (a Griesmer code) |
| **m₁₄(2,16) ≤ 213** | PG(2,16) has no 3-fold blocking set of 59 points | no (214,14)-arc; no linear [214,3,200]₁₆ code (a Griesmer code) |

The lower bound 195 is the example listed in Ball's table. For m₁₄ the entry stays open at 210–213. A search on 2026-12-29 (Ball's table, arXiv, general web search for "(199,13)-arc", "(214,14)-arc" and multiple blocking sets in PG(2,16)) found no claim settling either entry. The preprint arXiv 2512.24689 ("Small 3-fold blocking sets in PG(2,pⁿ)") constructs 3-fold blocking sets of size 3(q + √q + 1), which is 63 points for q = 16 (the 210 of the table), and gives no lower bound for q = 16. **The result has not been reviewed by a person.**

This continues the series `arcs-pg2-11`, `arcs-pg2-13`, `arcs-pg2-13-m12`, `arcs-pg2-16` (m₁₂ = 180, m₉ = 129) and `arcs-pg2-17-m13` (m₁₃(2,17) = 205).

## Method in short

1. **Local lemma** (from the earlier work): at a point of B the excesses of the 17 lines form a binary form G of degree D = N + 16 − 17t whose coefficients g_{D−15}, …, g₁₅ vanish. Pattern lists from two enumerators (`enum16.c`, direct expansion; `enumv16.c`, new, interpolation form) agree for every list used. No line lies inside B.
2. **Counting** (pair identity and Bonferroni on the profiles of the 17 parallel classes, two programs): excludes 74- and 75-point 4-fold blocking sets outright, and all but one value of the longest secant for 76, 77 (4-fold) and 59 (3-fold) points.
3. **Searches** (projection formulation, two programs: `searchL.c` from `arcs-pg2-16` with annihilator keys, and the new `searchM.c` with a Howell-form coset test, different order and normalisation): no solution for 76 points (4 cases) and for 59 points (8 cases).
4. **77 points** needed structure: for longest secant 8 every pattern is (even-or-all-ones vector) + unit vector, so the 17 "extra lines" are concurrent or form a dual hyperoval with L∞; the 2,058 dual hyperoval classes fail a mod 4 test, the concurrent case is searched (M and L agree). For longest secant 9 a parity argument shows that exactly one parallel class has the all-ones vector; branching on it, M finds nothing in all 39 branches, and L confirms (one case also without the parity argument).

| Size | Longest secant | Result | How |
|---|---|---|---|
| 4-fold, 74 | 6 | impossible | counting |
| 4-fold, 75 | 6, 7 | impossible | counting |
| 4-fold, 76 | 6, 7 / 8 | impossible | counting / L and M (4 cases) |
| 4-fold, 77 | 5, 6, 7 / 8 / 9 | impossible | counting / mod 4 + M and L / parity + M and L |
| 3-fold, 59 | 5, 6, 7 / 8 | impossible | counting / L and M (8 cases) |

Running times: the 59- and 76-point searches take seconds to minutes; the 77-point searches took about 25 CPU hours in all, including two unfinished runs (4 cores).

## What is not done

* **m₁₄ ≤ 212** (no 3-fold blocking set of 60 points): the counting test leaves every longest secant 5–9 with 21 to 1,526 profile combinations, and the lists are larger (up to 70,924 patterns). Not attempted here.
* No formal (Lean) proof; the hand arguments (lemma, interpolation form, counting, parity, mod 4) are written out in PROOF.md but not machine-checked. The searches are deterministic and give no certificate; they were checked by re-running with a second program and by positive controls.

## Files

* `src/` programs (sources taken from `arcs-pg2-16` and `arcs-pg2-17-m13` are marked in PROOF.md), `scripts/run_all.sh` the order in which they were run.
* `lists/` pattern lists (gzip), cases, dual hyperoval classes, point types, allowed profile vectors.
* `logs/` enumerator comparison, counting, structure and mod 4 checks, controls, every search log.
* `CHECK.txt` SHA-256 of every file.

## References

* S. Ball, Table of bounds on three dimensional linear codes or (n,r) arcs in PG(2,q), web.mat.upc.edu/simeon.michael.ball/codebounds.html (2026-12-14).
* S. Ball, Multiple blocking sets and arcs in finite planes, J. London Math. Soc. 54 (1996) 581–593.
* Small 3-fold blocking sets in PG(2,pⁿ), arXiv 2512.24689.
* Earlier work in this series: `arcs-pg2-16`, `arcs-pg2-17-m13` (and `arcs-pg2-11`, `arcs-pg2-13`, `arcs-pg2-13-m12`).
