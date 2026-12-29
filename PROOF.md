# Proof details

Calculations and writing were done with the help of AI Assistant (2026-12-29). Nobody has reviewed this proof; it rests on hand arguments written here and on computer enumerations and searches that were checked by independent programs, but not by a person.

Notation. PG(2,16) has 273 points and 273 lines, each line has 17 points. A *t-fold blocking set* B meets every line in at least t points. The complement of an (n,r)-arc is a (17 − r)-fold blocking set of 273 − n points, and a t-fold blocking set stays one when points are added. So

* m₁₃(2,16) ≤ 196 ⇔ there is no 4-fold blocking set of 76 points (then none of 74 or 75 either),
* m₁₄(2,16) ≤ 213 ⇔ there is no 3-fold blocking set of 59 points.

For a line L let e(L) = |L ∩ B| − t ≥ 0 (the excess). The field 𝔽₁₆ is 𝔽₂[z]/(z⁴ + z + 1); field elements are written as integers 0..15 (bit i = coefficient of zⁱ), as in the earlier repository `arcs-pg2-16`.

## 1. Counting on all lines

Σ_L |L∩B| = 17N and Σ_L |L∩B|(|L∩B| − 1) = N(N − 1). With e = |L∩B| − t this gives Σe and Σe². Through a point P ∉ B the 17 excesses add up to S0 = N − 17t, through a point of B to S1 = N + 16 − 17t. So a line that has a point outside B has e ≤ S0.

| t, N | Σe | Σe² | Σe²/Σe | largest excess E of a line not inside B |
|---|---|---|---|---|
| 4, 74 | 166 | 964 | 5.81 | 6 ≤ E ≤ 6 |
| 4, 75 | 183 | 993 | 5.43 | 6 ≤ E ≤ 7 |
| 4, 76 | 200 | 1024 | 5.12 | 6 ≤ E ≤ 8 |
| 4, 77 | 217 | 1057 | 4.87 | 5 ≤ E ≤ 9 |
| 3, 59 | 184 | 864 | 4.70 | 5 ≤ E ≤ 8 |

(Some line has e ≥ Σe²/Σe.) A line inside B has excess 17 − t (13 or 14); the lemma below excludes it.

## 2. Local lemma

Let P ∈ B. On the pencil of lines through P choose a projective coordinate, and let G_P = ∏_{M∋P} ℓ_M^{e(M)}, a binary form of degree D = N + 16 − 17t = S1. With S = X¹⁶Y + XY¹⁶, the coefficient of S^{t−1}G_P at every monomial XᵃYᵇ with a + b = N − 1 and ⌊a/16⌋ + ⌊b/16⌋ < t is zero. This is the lemma of the `arcs-pg2-13` work; the `arcs-pg2-16` README explains why the proof holds for every prime power q (it only uses that (X^q − X, Y^q − Y) is the ideal of the points of AG(2,q) and that GL(2,q) preserves (X^q, Y^q)).

Over 𝔽₁₆, S^{t−1} has 0/1 coefficients, so the conditions are 𝔽₂-linear in the coefficients g_i of G_P = Σ g_i XⁱY^{D−i}. Row reduction (`src/gcond16.py`) gives, for every (t, N) used here,

  g_lo = g_{lo+1} = … = g₁₅ = 0, lo = D − 15.

| t, N | D | lo |
|---|---|---|
| 4, 74 | 22 | 7 |
| 4, 75 | 23 | 8 |
| 4, 76 / 3, 59 | 24 | 9 |
| 4, 77 | 25 | 10 |

So the conditions depend only on D, and the pattern lists for (4,76) and (3,59) are the same.

**Interpolation form.** Put the largest excess E of the pencil at the coordinate ∞, so G_P = Y^E h(X,Y) with h(x) = ∏_{c∈𝔽₁₆}(x − c)^{e_c} of degree d = D − E. Write h = u·(x¹⁶ − x) + r with deg r ≤ 15. The coefficients of xˡᵒ … x¹⁵ of u·x vanish (deg(u·x) = d − 15 < lo), so the lemma says deg r ≤ lo − 1. Now r is the interpolation polynomial of v(c) = h(c), and v vanishes exactly on the support Σ = {c : e_c > 0}; the coefficient of x^j (j ≥ 1) in r is Σ_c v(c) c^{15−j}. Hence a pattern is allowed iff Σ = 𝔽₁₆, or |Σ| ≤ lo − 1 and Σ_c v(c)cᵏ = 0 for k = 0 … 15 − lo.

**Pattern lists.** A pattern is the vector of the 17 excesses through a point of B. Two enumerators list the patterns with the value E at ∞ and every other entry ≤ E:

* `src/enum16.c` (from `arcs-pg2-16`): all compositions, S^{t−1}G expanded directly;
* `src/enumv16.c` (new): the interpolation form, by supports and exponents.

Their outputs are identical after sorting for every list used in the proof (`logs/enum_compare.txt`).

| D | E = 5 | 6 | 7 | 8 | 9 | E = 17 − t (line inside B) |
|---|---|---|---|---|---|---|
| 22 (4, 74) | — | 69 | 0 | 0 | 0 | 0 |
| 23 (4, 75) | — | 1056 | 69 | | | 0 |
| 24 (4, 76; 3, 59) | 15856 | 8616 | 1104 | 339 | | 0 (E = 13 and E = 14) |
| 25 (4, 77) | 70924 | 49696 | 9336 | 5184 | 339 | |

No line lies inside B, and with section 1 the longest secant has the excess E listed there.

## 3. Projection formulation and the counting test

Move a longest secant L∞ (excess E) to the line at infinity; its t + E points of B are directions "in B", its 17 − t − E other points directions "outside B". Let A = B ∖ L∞, |A| = N − t − E. For a direction D, the 16 affine lines of direction D carry k = e + t − 1 points of A (D ∈ B) or k = e + t (D ∉ B). For D ∈ B the excess vector (e over the 16 lines, plus E at L∞) is an allowed pattern from the list; for D ∉ B the 16 excesses add up to S0 − E. As in the earlier work, by inversion on AG(2,16) such a choice of 17 vectors comes from a t-fold blocking set of size N if and only if the excesses through every affine point add up to S0 or S1.

For a direction let P_D = Σ k(k − 1) over its 16 lines and H_D the largest k.

* **(P) pair identity:** two points of A lie on exactly one affine line, so Σ_D P_D = |A|(|A| − 1).
* **(B) Bonferroni:** lines of different directions meet in one affine point, so |A| ≥ Σ_{D∈S} H_D − C(|S|, 2) for every set S of directions.

Both depend only on the multiset of profiles (P_D, H_D). Two programs check every multiset: `src/count16.py` (dynamic programming over (Σ P, multiset of H)) and `src/countcheck.c` (from `arcs-pg2-17-m13`, explicit multisets). They agree everywhere (`logs/counting.txt`):

| t, N, E | |A| | needed Σ P | multisets left |
|---|---|---|---|
| 4, 74, 6 | 64 | 4032 | 0 |
| 4, 75, 6 | 65 | 4160 | 0 |
| 4, 75, 7 | 64 | 4032 | 0 |
| 4, 76, 6 | 66 | 4290 | 0 |
| 4, 76, 7 | 65 | 4160 | 0 |
| 4, 76, 8 | 64 | 4032 | 14 |
| 3, 59, 5 | 51 | 2550 | 0 |
| 3, 59, 6 | 50 | 2450 | 0 |
| 3, 59, 7 | 49 | 2352 | 0 |
| 3, 59, 8 | 48 | 2256 | 14 |
| 4, 77, 5 | 68 | 4556 | 0 |
| 4, 77, 6 | 67 | 4422 | 0 |
| 4, 77, 7 | 66 | 4290 | 0 |
| 4, 77, 8 | 65 | 4160 | 187 |
| 4, 77, 9 | 64 | 4032 | 19 |

Example (t = 4, N = 74, E = 6): the 69 patterns have profiles (192, 4), (232, 9), (240, 7), and the 7 outside directions have the zero vector, P = 192. Then Σ P ≤ 10·240 + 7·192 = 3744 < 4032.

So **74- and 75-point 4-fold blocking sets do not exist by counting alone** (m₁₃ ≤ 197), and the remaining cases are (4,76,8), (3,59,8), (4,77,8), (4,77,9).

## 4. Searches for (4, 76, 8) and (3, 59, 8)

In both cases the outside directions have the zero vector, the directions in B take one of the 339 patterns of the list (D = 24, E = 8), and the points of L∞ outside B (5 resp. 6 points) are taken up to PGL(2,16): 4 resp. 8 cases (`src/cases16.py`). The maps (x, y) ↦ (λx + a, λy + b) fix every direction; they are used to normalise the first direction in B under c ↦ λc + β and the second under translations.

* **Program L** (`src/searchL.c`, keys from `src/mkkeysL.py`, from `arcs-pg2-16`): static order, Z/16 coset condition with annihilator keys.
* **Program M** (`src/searchM.c`, new): static order in a different direction order, the same kind of Z/16 coset condition but computed with an own Howell-form routine (normal forms of cosets instead of annihilators), normalisation of the last two directions in B by lexicographically largest representatives, point capacity and exact line counts.

| case | L | M |
|---|---|---|
| (3, 59, 8), 8 cases | 0 solutions, 1–2 s each | 0 solutions, 2–3 s each |
| (4, 76, 8), 4 cases | 0 solutions, 166–257 s each | 0 solutions, 273–387 s each |

Hence **m₁₄(2,16) ≤ 213 and m₁₃(2,16) ≤ 196.** Logs: `logs/L_*.out`, `logs/M_*.out`.

## 5. The case N = 77 (t = 4)

Here S0 = 9, S1 = 25, and after section 3 only E = 8 (5 points of L∞ outside B, 4 cases) and E = 9 (4 points outside, 3 cases: `lists/cases456.txt`) are left. Let W be the list of the 339 vectors of the case D = 24, E = 8 (shapes: all ones (1); 2 on an 8-set (30); 4 on a 4-set (140); 6 on one position and 2 on five (48); 8 on two positions (120)). Every vector of W is either the all-ones vector or has only even entries ("constant mod 2").

**5.1 E = 9.** The 339 patterns of the list (D = 25, E = 9) are exactly the vectors of W (same shapes). The outside directions have the zero vector. Let a be the number of directions in B with the all-ones vector.

* *a is odd:* at every affine point Q the 17 excesses add up to S0 or S1, both odd; all other vectors are even, so the sum is ≡ a (mod 2).
* *a ≤ 1:* every allowed profile multiset of section 3 contains at least three directions with profile (304, 11), i.e. a line ℓ with excess 8 (11 points of A, 12 of B). The 16 affine points of ℓ include 5 points outside B. At such a point Q the excesses add up to S0 = 9, and ℓ contributes 8, so at most one further line through Q has positive excess; every all-ones direction gives such a line. Hence a ≤ 1.

So exactly one direction d₁ ∈ B has the all-ones vector. For each of the 13 possible d₁ (`src/mkdom_t1.py`) the direction d₁ keeps only the all-ones vector, all other directions in B lose it, and only the 7 allowed profile vectors with a = 1 are kept for the pruning option. Program M: **0 solutions in all 39 branches** (255–1238 s each; the three branches with d₁ = 16 were first run with an order that left the normalisation on the single-vector direction and were rerun with the final order, 345–425 s).

**5.2 E = 8: structure.** Every one of the 5184 patterns (D = 25, E = 8) is w + e_g for exactly one w ∈ W and one position g, and conversely every w + e_g with all entries ≤ 8 is in the list (checked by computer for all of them, `logs/structure_E8.txt`). Directions outside B have a unit vector e_g. Call the line of intercept g in direction D the extra line ℓ_D (17 extra lines, one per direction). At an affine point Q let n(Q) be the number of extra lines through Q. The excess sum at Q is Σ_D w_D(Q) + n(Q) ∈ {9, 25}, so n(Q) ≡ 1 + a (mod 2) for all Q. Since Σ_Q n(Q) = 17·16 and Σ_Q C(n(Q), 2) = C(17, 2), either (i) n ≡ 1: Σ(n − 1) = 16 over values n − 1 ∈ {0, 2, 4, …} with Σ C(n, 2) = 136 forces one point on all 17 lines (concurrent), or (ii) n ≡ 0: Σ n(n − 2) = 0 forces n ∈ {0, 2}, no three extra lines concurrent, i.e. the extra lines and L∞ form a dual hyperoval. This is the same argument as step 4 of `arcs-pg2-16`.

**5.3 E = 8, dual hyperovals.** The dual hyperovals through L∞, normalised by translations (`src/dualhyp.c`): 30,870 sets, 2,058 classes under homotheties (`src/mkreps.py`), byte-identical to the list of `arcs-pg2-16`. Mod 4 every w ∈ W is ε·1 + 2·1_S with S empty, an 8-set or a 6-set. With n ∈ {0, 2} and point sums ≡ 1 (mod 4): a is odd and m(Q) = #{D : c_D(Q) ∈ S_D} equals (1 − a)/2 + n(Q)/2 (mod 2), so m is h or 1 + h with h = n/2. The 𝔽₂-span of the ridge functions of all such sets S in all directions in B has dimension 17 (with constants) in each case, and neither h nor 1 + h lies in it for any of the 2,058 classes, in all 4 cases (`src/mod4hyp2.py`, `logs/mod4hyp2.txt`).

**5.4 E = 8, concurrent extra lines.** Translate the common point to the origin O: every direction in B has v_D = w_D + e_0, every outside direction e_0 (`src/mkdom_conc.py`); only homotheties are left for normalisation. Now n is odd, so a is even. The allowed profile multisets contain at least two lines with excess 8; such a line has w = 8 at an intercept c ≠ 0 (w(0) = 7 is impossible), so it misses O, and at each of its 5 affine points Q ∉ B (n(Q) = 1) the sum 9 = 8 + 1 + (rest) leaves no room for an all-ones direction: a = 0. The all-ones vector is removed (`src/filt_a0.py`) and only the 163 profile vectors with a = 0 are kept. At O the excesses through O are all odd and add up to 25, so O ∈ B; the point-type option of program M uses the 86 multisets of all allowed patterns with D = 25 (`lists/types_D25.txt`). Program M: **0 solutions in all 4 cases** (3534–3828 s each).

**5.5 Cross-checks with program L.** L (no point types, no profile pruning) on the same 4 concurrent case files: 0 solutions (2045–3063 s each). L on the full E = 9 case with points {0, 1, 2, 10} outside B, *without* the argument of 5.1 (all 339 vectors in every direction): 0 solutions (about 6 CPU hours). (The same full L search on the other two E = 9 cases was stopped after about 3 CPU hours each, unfinished, and replaced by the branches.) L on the 26 branch files of these two cases (keys from each file's own lists, `scripts/runLc.sh`): 0 solutions in all 26 (100–241 s each). L uses neither the point types nor the profile pruning, so the E = 8 concurrent result does not depend on the type list, and for one E = 9 case not even on the parity argument of 5.1.

Hence there is no 4-fold blocking set of 77 points in PG(2,16), and **m₁₃(2,16) = 195** (the lower bound is the (195,13)-arc in Ball's table).

## 6. Checks

* **Two enumerators** for every pattern list (section 2).
* **Two implementations of the counting test** (section 3); `src/survivors.py` is a third, used to write the allowed profile vectors for the pruning option of program M; its counts (14, 187, 19) agree.
* **Two search programs** (section 4) written separately; L comes from the earlier repository (where it was checked with positive controls), M is new.
* **Pattern lists for the point types.** The 86 types use the D = 25 lists for E = 1…9; those for E = 5…9 are checked by both enumerators, those for E = 1…4 come from `enumv16.c` only. Only the M runs of 5.4 use them, and program L (no types) gives the same result there.
* **Positive controls for M.** `src/control16.py` builds a random minimal t-fold blocking set (t = 3: 82–83 points, t = 4: 102–103 points), moves a longest secant to L∞ and gives every direction the AGL(1,16)-orbit of its true vector plus 6 random decoy orbits; `src/checkctl.py` checks every solution. M finds exactly the planted set in 4 of 4 controls (first version and final version), also with the point-type option (types taken from the planted set) in 2 of 2, and with HOM=1 (homotheties only) all 256 translates of it; with one of the types removed it finds nothing (`logs/controls.txt`). The profile-pruning option (SURV) has no positive control: the controls' lists are AGL(1,16)-orbits, not lemma lists, so there are no matching profile vectors; its effect is checked only by L agreeing without it.
* Tried and dropped as second programs: a CP-SAT model (OR-Tools 9.15) of the same formulation did not finish one (3, 59, 8) case in 800 s (with normalisation: 25 min), program A of the earlier repository did not finish it in 10 minutes.

## 7. Limits

* The local lemma, its interpolation form, the counting identities and the parity and mod 4 arguments are hand proofs, not formal (Lean) proofs.
* Pattern lists, counting and searches are computer results; the searches are deterministic and produce no certificate.
* The positive controls use larger blocking sets than the sizes excluded here.
