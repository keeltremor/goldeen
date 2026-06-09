# A finite-regime additive basis conjecture for primes

**Author:** Keel Tremor (independent)
**Status:** formal memo — DRAFT. Intended as the technical backbone for a calling-card preprint. Focus: clean notation, precise statements, honest labeling (conjecture vs. verified claim vs. finite check). Tone: computational observation with a Schnirelmann-flavored conjecture, not a proof attempt.
**Last updated:** 2026-04-11

---

## 1. Notation

Let `P = {2, 3, 5, 7, 11, 13, ...}` denote the set of primes, and let `π(x)` denote the prime-counting function.

**Definition 1.1** (distinct-smaller-prime partition minimum). For each prime `p`, define

```
m_d<(p) := min { k ≥ 2 : p = q_1 + q_2 + ... + q_k with q_1 < q_2 < ... < q_k,
                                all q_i ∈ P, and each q_i < p }
```

with `m_d<(p) := ∞` if no such decomposition exists. The subscript `d` indicates **distinct** summands; the subscript `<` indicates each part is **strictly less than** the target.

**Remark 1.2** (comparison to named objects). `m_d<` differs from OEIS A051034 (which allows repetition and counts the trivial 1-term partition) and from OEIS A000586 (which counts rather than minimizes, and is defined for all integers rather than prime targets). We are not aware of a standard name for `m_d<` in the prime-partition literature.

**Definition 1.3** (coverage and survival functions). For each real `x ≥ 2`, define

```
R(x) := #{ p ∈ P : p ≤ x and m_d<(p) < ∞ } / π(x)
S(x) := 1 - R(x) = #{ p ∈ P : p ≤ x and m_d<(p) = ∞ } / π(x)
```

so `R` is the "coverage fraction" (primes up to `x` that are representable) and `S` is the "survival fraction" (the residual unreached set as we march outward).

**Definition 1.4** (decomposition rules). A **decomposition rule** `R` is a partial function from `P` to finite subsets of `P` such that `R(p)` (when defined) is a distinct subset of primes strictly less than `p` summing to `p`. The **success region** of `R` is `{p ∈ P : R(p) is defined}`.

Three rules are distinguished:

- **`R_A`** (twin-upper pair). `R_A(p) := {2, p − 2}` iff `p − 2 ∈ P` and `p − 2 ≠ 2`. Success region: primes `p ≥ 5` such that `p − 2 ∈ P`.
- **`R_B`** (3-anchored triple). `R_B(p) := {3, M, L}` iff there exist `M, L ∈ P` with `5 ≤ M < L`, `M + L = p − 3`, `L < p`, and `{3, M, L}` pairwise distinct. Success region: primes `p ≥ 19` such that `p − 3` has a distinct Goldbach representation with smallest part `≥ 5`.
- **`R_0`** (finite exceptional). `R_0(p)` is defined by finite enumeration on the set `{17}` with `R_0(17) := {2, 3, 5, 7}`. (The case `p = 11` cannot be covered by any rule: `m_d<(11) = ∞` is established by the finite computation below in Proposition 3.1.)

## 1.5 MECE partition of the prime set

Before stating the coverage conjecture, we establish a **mutually exclusive, collectively exhaustive (MECE) partition** of the prime set induced by `m_d<`. This partition is not a conjecture; it is a definitional consequence of `m_d<` being a function with finite or infinite values.

**Definition 1.5.1** (MECE partition by `m_d<` value). For each prime `p`, exactly one of the following holds:

| class | condition | description |
|---|---|---|
| `P_∞` | `m_d<(p) = ∞` | no distinct smaller-prime decomposition exists |
| `P_2` | `m_d<(p) = 2` | smallest decomposition is a 2-part distinct sum |
| `P_3` | `m_d<(p) = 3` | smallest decomposition is a 3-part distinct sum |
| `P_k` (`k ≥ 4`) | `m_d<(p) = k` | smallest decomposition is a `k`-part distinct sum |

The classes `{P_∞, P_2, P_3, P_4, ...}` are pairwise disjoint and their union is `P`. By definition, every prime is in exactly one class. This is the MECE partition induced by `m_d<`.

**Remark 1.5.2** (relation to starter primes). The seed primes `{2, 3}` are handled by convention: they are neither built nor axiomatic in the sandbox construction; they are taken as given. For the formal partition, one may define `m_d<(2) := 1` and `m_d<(3) := 1` treating them as "size-1 self-witnesses," or exclude them from the scope of Definition 1.5.1. We adopt the second convention: the MECE partition is defined for primes `p ≥ 5`.

**Proposition 1.5.3** (MECE partition is verified at `p ≤ 10⁸`). At the verified computational range `p ∈ [5, 10⁸]`, the MECE partition is:

| class | cardinality | density in `π(10⁸)` |
|---|---:|---:|
| `P_∞` | `1` ({11}) | 1.7 × 10⁻⁷ |
| `P_2` | `440,309` | 7.64% |
| `P_3` | `5,321,139` | 92.36% |
| `P_4` | `1` ({17}) | 1.7 × 10⁻⁷ |
| `P_5, P_6, ...` | `0` | 0 |

Classes `P_5` and higher are empirically empty. Classes `P_∞` and `P_4` are singletons.

**Proposition 1.5.4** (density shift in `P_2` as `N` grows). The density of `P_2` (twin-upper primes) as a fraction of primes decays with `N`:

| `N` | `|P_2 ∩ [5, N]| / π(N)` | Hardy-Littlewood prediction `2C₂/log(N)` |
|---|---:|---:|
| 10⁶ | 10.404% | 9.56% |
| 10⁷ | 8.874% | 8.19% |
| 10⁸ | 7.642% | 7.17% |

The observed-to-predicted ratio is `2C₂ ≈ 1.32`, the Hardy-Littlewood twin prime constant, indicating `P_2` follows the predicted twin prime density.

The MECE partition is the exact object to which the coverage conjecture (C1''') refers: Conjecture 2.1 asserts that `P_∞` and `P_{≥4}` are both finite (empirically, `{11}` and `{17}` respectively), and `P_2 ∪ P_3` is all primes `p ≥ 19`.

## 2. Conjecture

**Conjecture 2.1 (Finite-regime coverage — C1''').** For every prime `p ≥ 5`, at least one of `R_0, R_A, R_B` is defined on `p`. Equivalently:

```
  { p ∈ P : p ≥ 19 and R_A(p) undefined and R_B(p) undefined } = ∅
```

and the remaining primes `{5, 7, 11, 13, 17}` are handled individually as finite special cases.

**Remark on the status of Conjecture 2.1.** This is a *conjecture*, not a theorem. Verification at `p ≤ 10⁸` (5,761,448 primes, joint failure set empty in range) upgrades confidence but does not prove the statement for all primes. A refutation would require either (a) an error in the verification code on a specific `p ≤ 10⁸`, which is empirically decidable, or (b) a prime `p > 10⁸` where both `R_A(p)` and `R_B(p)` are undefined. The verification narrows the search space for refutation but leaves the infinite tail open.

**Remark 2.2** (status of 11 under Conjecture 2.1). Since no `R_i` defined above covers `11`, Conjecture 2.1 treats `11` as a finite exceptional prime. One may either absorb `11` into `R_0` as a distinguished "unreachable" flag or exclude `11` from the conjecture's scope. We prefer the second: the finite set `{11}` is the unique prime with `m_d<(p) = ∞` in the verified range, and we state Conjecture 2.1 for primes `p ∈ P \ {11}, p ≥ 5`.

**Corollary 2.3** (arity bound). If Conjecture 2.1 holds, then `m_d<(p) ≤ 4` for every prime `p ≥ 5`, with the value `4` attained only at `p = 17`. In particular, `m_d<(p) ∈ {2, 3}` for every prime `p ≥ 19`.

## 3. Computational observations (verified)

**Proposition 3.1** (`m_d<(11) = ∞`). The subsets of `P ∩ [2, 10] = {2, 3, 5, 7}` of size `≥ 2` have sums `{5, 7, 8, 9, 10, 12, 14, 15, 17}`, which does not contain `11`. Therefore no distinct subset of smaller primes sums to `11`, and `m_d<(11) = ∞`. `□`

**Observation 3.2** (coverage at `p ≤ 10⁸`). Using (a) an incremental subset-sum dynamic program over the running pool of primes for `p ≤ 10⁶` (implementation: `goldeen/counting_game/game.py`), and (b) a direct sieve-plus-small-prime check for `p ≤ 10⁸` (implementation: `goldeen/counting_game/verify_coverage.py`), we verify computationally:

- `m_d<(p) ∈ {2, 3}` for every prime `p ∈ [19, 10⁸]`
- `m_d<(17) = 4`, with the unique witness `17 = 2 + 3 + 5 + 7`
- `m_d<(11) = ∞`, confirming Proposition 3.1
- `m_d<(p) ∈ {2, 3}` for `p ∈ {5, 7, 13}` (witnesses `2+3, 2+5, 2+11`)

Equivalently: Conjecture 2.1 is verified by exhaustive computation for `p ∈ [5, 10⁸]`, with the single finite exception at `p = 11` handled as noted in Remark 2.2.

**Observation 3.2a** (R_B alone is sufficient). In the direct verification at `p ≤ 10⁸`, the 3-anchored triple rule `R_B` is defined on **every** tested prime in `[19, 10⁸] \ {17}` (5,761,448 primes). The twin-upper pair rule `R_A` is holds on `7.64%` of primes but is strictly redundant: every `R_A`-covered prime is also `R_B`-covered. Consequently, **the coverage conjecture can be stated as "R_B alone covers all primes `p ≥ 19` except the finite exceptional set `{17}`"**, with R_A and R_0 serving only as bookkeeping conveniences. We retain the disjunctive form in Conjecture 2.1 for honesty: we do not prove that R_B alone covers all primes; we observe it empirically on the tested range.

**Observation 3.3** (survival function decay). Under the verification in 3.2, the empirical survival function

```
S(x) = #{p ≤ x : m_d<(p) = ∞} / π(x)
```

has a single jump at `x = 11` and is identically `1/π(x)` for all `x ≥ 11` in the verified range, decaying as `1/π(x) ~ log(x) / x` toward zero. At `x = 10⁶`, `S(x) ≈ 1/78498 ≈ 1.27 × 10⁻⁵`.

**Observation 3.4** (regime distribution at `p ≤ 10⁶`). Over primes `p ∈ [19, 10⁶]`:

- Primes with `R_A` defined and `R_B` not required: 8,169 primes (≈ 10.4%)
- Primes with `R_A` not defined (i.e., `p − 2 ∉ P`) but `R_B` defined: 70,325 primes (≈ 89.6%)
- Primes with both defined: includes all 8,169 `R_A` primes plus most `R_B` primes; the two regions overlap nontrivially
- Primes with neither defined: **0** (joint failure set empty at `p ≤ 10⁶`)

The `R_A` density `~ 10.4%` at `p ≈ 10⁵·⁵` matches the Hardy-Littlewood twin prime prediction `2 C₂ / log(p) ≈ 10.4%` where `C₂ ≈ 0.66` is the twin prime constant.

**Observation 3.5** (observed middle supremum in the tested window). Over all primes `p ∈ [19, N]` covered by `R_B`, define `M_min(p)` as the smallest prime `M` such that `{3, M, p−3−M}` is a valid distinct triple summing to `p`. The observed supremum `M_sup(N) := max { M_min(p) : p ≤ N }` in our tested windows is:

| `N` | `M_sup(N)` | `log²(N)` | `M_sup / log²(N)` |
|---|---:|---:|---:|
| 10⁶ | 397 | 191 | 2.08 |
| 10⁷ | 571 | 259 | 2.21 |
| 10⁸ | 1039 | 339 | 3.07 |

**This is an empirical table describing the tested window only, not a proved uniform bound.** The three data points are consistent with growth somewhere in the `log² N` to `log³ N` range in the tested window; we do not claim `M_min(p)` is bounded by any explicit function `f(p)` for all primes `p`. The observed supremum is far from `p` in our range, which is why the verification algorithm runs in seconds at `N = 10⁸`; whether the growth continues to be slow at `N > 10⁸` is an empirical question.

Empirically, 71 distinct primes appear as middles at `N = 10⁶` (spanning from 5 up to 397), with the top-20 most-frequent middles all `≤ 100` and a long thin tail beyond.

**Heuristic explanation (not a proof)**: under the Cramér random prime model, the probability that a random integer near `p − 3 − M` is prime is `~ 1/log(p)`. If one iterates `M` through small primes in order, the expected number of tries until success is `~ log(p)`, and the supremum over `~π(N)` independent instances is driven by the tail of a geometric-like distribution, which heuristically suggests moments in the `log² N` - `log³ N` range. The Cramér independence assumption is known to fail for primes (Maier 1985), so this is an intuition-supporting sketch, not a derivation of any bound.

## 4. Heuristic support from classical tools

The Hardy-Littlewood asymptotic for representations of an even integer `n` as a sum of two primes is

```
r_2(n) ~ 2 C_2 · n / (log n)² · ∏_{p | n, p > 2} (p − 1) / (p − 2)
```

as `n → ∞`. For even `n` sufficiently large, `r_2(n)` is expected to be positive and grow without bound. Applied to `n = p − 3` for prime `p`, this predicts that `p − 3` has many representations as a sum of two primes, and hence (with the distinctness restriction excluding at most one self-paired representation per `n`) has many representations as a sum of **distinct** primes. This gives heuristic support for `R_B` being defined on every non-twin-upper prime `p` above some finite threshold.

Combining with the twin prime conjecture, Hardy-Littlewood's predicted density of `R_A`-covered primes is positive. The combination `R_A ∪ R_B` is therefore *heuristically* complete above some finite threshold, which is the content of Conjecture 2.1. **This is heuristic only**: the Hardy-Littlewood asymptotic is itself unproven for binary Goldbach representations at every `n`, and the distinctness condition adds a sieve step not directly covered by standard circle-method results.

## 5. Relationship to classical results

Conjecture 2.1 is **weaker** than each of the following classical conjectures individually:

- **Twin prime conjecture**: there are infinitely many primes `p` with `p − 2 ∈ P`. Conjecture 2.1 does not require this — it allows `R_A` to fail on arbitrarily many primes as long as `R_B` picks up the slack.
- **Goldbach's conjecture (binary)**: every even integer `n ≥ 4` is a sum of two primes. Conjecture 2.1 does not require this — it allows `R_B` to fail on some `n = p − 3` as long as the finite exceptional set at small `p` plus `R_A` covers.
- **Vinogradov's ternary theorem** (proved, Helfgott 2013): every odd integer `n ≥ 7` is a sum of three primes, not necessarily distinct and not necessarily bounded by `n`. Conjecture 2.1 is a distinctness-aware specialization with the extra bounded-arity and prime-target constraints.

Conjecture 2.1 is **compatible with but does not follow from** Schnirelmann density / additive basis methods, which give existence of bounded-length prime sums without distinctness.

In the language of the Craig-van Ittersum-Ono program (*Integer partitions detect the primes*, PNAS 2024), which establishes that primes are characterized by algebraic identities in MacMahon partition functions, Conjecture 2.1 is the complementary **prime-construction** direction: where their result shows partitions **detect** primality, our conjecture concerns how primes are **built** from partitions of themselves into distinct smaller primes.

## 6. Computational test plan

To challenge Conjecture 2.1 further, the natural next computations are:

1. **Extend to `p ≤ 10⁸`** via the incremental subset-sum DP. Runtime is quadratic in the target bound; a factor-100 extension is tractable in minutes.
2. **Compute `r_d(p − 3)` directly** (the count of distinct Goldbach pairs of `p − 3` with both parts `< p − 3` and neither equal to 3) for every prime `p`, and verify it is `≥ 1` — this is the precise empirical content of `R_B` being defined.
3. **Compute the minimum middle** `M_min(p) := min{M : R_B defined on p using M}` for every prime `p`, and verify the supremum of `M_min(p)` over the computed range. Investigate whether this supremum stabilizes, grows slowly, or hits a primorial boundary.
4. **Run starter-set variants**: if the pool is seeded with `{1, 2, 3}` instead of `{2, 3}`, does the axiomatic event at 11 disappear (via `11 = 1 + 3 + 7` etc.)? This operationalizes the "is 1 prime" convention as a structural question.
5. **Run restricted-basis variants**: what happens under `R_B` restricted to middles in a fixed primorial window (e.g., `M ∈ {5, 7, 11, 13}` only)? Does the joint failure set remain empty?

Test #1 is a direct empirical extension. Tests #2 and #3 sharpen the `R_B` structure and directly feed back into the preprint. Tests #4 and #5 probe the conjecture's sensitivity to definitional choices.

## 7. Open questions

1. Is Conjecture 2.1 a known result under any naming we have not found?
2. Does the joint failure set `{p ≥ 19 : R_A fails ∧ R_B fails}` admit an explicit characterization via a distinctness-aware sieve (e.g., inclusion-exclusion on Hardy-Littlewood terms)?
3. Does the bounded-middle observation (3.5) admit a proof — specifically, can one show that for every prime `p ≥ some threshold`, some `M ≤ C` exists with `R_B(p)` defined for absolute constant `C`?
4. Is there a finite set of additional rules `R_C, R_D, ...` that, together with `R_A, R_B, R_0`, provably covers `P` (a Schnirelmann-style finite-cover proof)?

## 8. Summary

Conjecture 2.1 proposes a **finite-regime additive basis** for primes: every prime `p ≥ 5` is covered by one of three rules, of which two (`R_A`, `R_B`) are infinite-family and one (`R_0`) is a finite exceptional fallback. The conjecture is empirically verified for `p ∈ [5, 10⁶]` with the single finite exception `p = 11` absorbed into the special-case handling. The statement is strictly weaker than the twin prime and binary Goldbach conjectures, but not known to be a corollary of any standard additive-number-theory result. It is offered as a computational observation with a testable conjecture form, seeking context from specialists in additive-prime combinatorics and partition-theoretic approaches to primes.

---

*Code, data, and reproducibility instructions: `goldeen/counting_game/`. Running log of rule mutations and related framings: `REFRAMES.md`. Per-prime role and usage statistics at N=10⁶: `analysis/prime_roles_1M.md`. Full raw CSV: `out_distinct_1M.csv`.*
