# A minimum-arity distinct-prime partition function on prime targets: computational observations up to `10⁸`

**Keel Tremor**
`keeltremor@gmail.com`

**Target venue:** arXiv math.NT

---

## Abstract

For a prime `p`, let `m_d<(p)` denote the minimum number of pairwise distinct smaller primes whose sum equals `p`, with `m_d<(p) := ∞` if no such decomposition exists. Verifying this function on every prime `p ≤ 10⁸` via a direct sieve-based algorithm, we observe three structural facts: **(C1)** `m_d<(p) ∈ {2, 3}` for every prime `19 ≤ p ≤ 10⁸`; **(C2)** `m_d<(17) = 4`, with 17 the unique prime in range with this value, witnessed by `17 = 2 + 3 + 5 + 7`; **(C3)** `m_d<(11) = ∞`, with 11 the unique prime in range with no distinct-smaller-prime decomposition, established by direct enumeration of the subsets of `{2,3,5,7}`. We reformulate these observations as a Schnirelmann-style coverage conjecture (C1''') over three explicit rules — a twin-upper pair rule `R_A`, a 3-anchored triple rule `R_B`, and a finite exceptional fallback `R_0` for `{11, 17}` — and verify empirically that `R_B` alone covers every prime in `[19, 10⁸] \ {17}`. The smallest valid "middle" used by `R_B(p)` has observed supremum `1039` at `N = 10⁸`; we state this as an empirical window observation only, not as a proved uniform bound. A brief formal-power-series reformulation identifies `m_d<` with a specific bivariate coefficient in the distinct-subset generating function over primes. This is a computational note, not a proof; we seek context and framing from specialists in additive-prime combinatorics and partition-theoretic approaches to primality.

---

## 1. Introduction and definition

Let `P` denote the set of primes. For `p ∈ P`, define

```
m_d<(p) := min { k ≥ 2 : ∃ q_1 < q_2 < ... < q_k, all q_i ∈ P, all q_i < p, and Σ q_i = p }
```

with `m_d<(p) := ∞` if no such decomposition exists. The subscript `d` denotes **distinct** summands; the subscript `<` denotes each part is **strictly smaller than** the target.

Three simultaneous restrictions define this object, any one of which is classical to drop:

1. **Distinct summands** (`q_1 < q_2 < ...`). Dropping distinctness yields the sum-of-primes-with-multiplicity problem, directly related to Schnirelmann density and Vinogradov's theorem.
2. **Strictly smaller than target** (each `q_i < p`). Dropping this allows the trivial partition `p = p` at arity 1, turning the problem into OEIS A051034 (least number of primes summing to `n`).
3. **Prime target** (the argument `p` is itself prime, not a general integer). Dropping this gives distinct-prime partitions of general integers, classically studied by Gupta [Gupta 1955] and with asymptotic refinements in [Murthy-Brack-Bhaduri 2019].

We have not found a standard name for `m_d<` under all three simultaneous restrictions in the literature we have surveyed.

## 2. Computational observations

**Table 1.** `m_d<(p)` for small primes, with a smallest-first canonical witness.

| `p` | `m_d<(p)` | canonical witness |
|---:|---:|:---|
| 5 | 2 | 2 + 3 |
| 7 | 2 | 2 + 5 |
| 11 | ∞ | (none) |
| 13 | 2 | 2 + 11 |
| 17 | 4 | 2 + 3 + 5 + 7 |
| 19 | 2 | 2 + 17 |
| 23 | 3 | 3 + 7 + 13 |
| 29 | 3 | 3 + 7 + 19 |

**Proposition 2.1** (`m_d<(11) = ∞`). The subsets of `{2, 3, 5, 7}` of size `≥ 2` have sums `{5, 7, 8, 9, 10, 12, 14, 15, 17}`. Since `11` is not in this set, no distinct subset of primes strictly less than `11` sums to `11`. Therefore `m_d<(11) = ∞`. `□`

This is a finite enumeration, not a conjecture.

**Observation 2.2** (Coverage to `p ≤ 10⁸`). Using a direct sieve-plus-small-prime verification (code: `verify_coverage.py` at the repository linked in §7), we check `m_d<(p)` for every prime `p ≤ 10⁸` and find:

- **(C1)** `m_d<(p) ∈ {2, 3}` for every prime `p ∈ [19, 10⁸]`
- **(C2)** `m_d<(17) = 4`, and 17 is the unique prime in `[5, 10⁸]` with this value, witnessed uniquely by `2 + 3 + 5 + 7`
- **(C3)** `m_d<(11) = ∞`, and 11 is the unique prime in `[5, 10⁸]` with no distinct-smaller-prime decomposition

**Distribution at `p ≤ 10⁸`** (5,761,448 primes `p ≥ 19` tested, after excluding the finite exceptional set `{11, 17}`):

| value of `m_d<(p)` | count | fraction |
|---|---:|---:|
| 2 | 440,309 | 7.64% |
| 3 | 5,321,139 | 92.36% |
| ≥ 4 | 0 | 0.00% |

The fraction at value `2` (primes `p` with `p − 2` prime — "twin-upper" primes) decays with `p` consistently with the Hardy-Littlewood twin prime density `2 C₂ / log(p)` where `C₂ ≈ 0.66` is the twin prime constant: observed 10.4% at `[10⁵, 10⁶)`, 8.87% at `[10⁶, 10⁷)`, 7.64% at `[10⁷, 10⁸)`.

**A note on what verification does.** Verification at `p ≤ 10⁸` does not convert (C1) or (C2) into theorems. It upgrades confidence: a skeptic wishing to refute either must either (a) find an error in the verification code for some specific `p ≤ 10⁸`, or (b) exhibit a prime `p > 10⁸` where the claim fails. We have narrowed the search space for both; we have not closed either.

## 3. Coverage-by-rules reformulation

The observations above admit a reformulation as a **finite-regime coverage conjecture** over three explicit decomposition rules. A *decomposition rule* is a partial function from `P` to finite subsets of `P` such that `R(p)` (when defined) is a distinct subset of primes strictly smaller than `p` summing to `p`.

**Definition 3.1.** Three rules:

- **`R_A`** (twin-upper pair). For a prime `p ≥ 5`, `R_A(p) := {2, p − 2}` iff `p − 2 ∈ P`. Success region: primes with `p − 2` prime.
- **`R_B`** (3-anchored triple). For a prime `p ≥ 19`, `R_B(p) := {3, M, L}` iff there exist primes `M, L` with `5 ≤ M < L`, `M + L = p − 3`, and all of `{3, M, L}` pairwise distinct. Success region: primes with `p − 3` expressible as a sum of two distinct primes neither equal to `3`.
- **`R_0`** (finite exceptional fallback). `R_0(17) := {2, 3, 5, 7}`. The prime `11` remains uncovered by `R_0, R_A, R_B` by Proposition 2.1.

**Conjecture 3.2 (C1''').** For every prime `p ≥ 5` with `p ≠ 11`, at least one of `R_0(p), R_A(p), R_B(p)` is defined. Equivalently, the *joint failure set*

```
   { p ∈ P : p ≥ 19 and R_A(p) undefined and R_B(p) undefined }
```

is empty.

**Verification and observation 3.3.** Conjecture 3.2 is verified for all primes `p ≤ 10⁸`. Moreover, in the verified range, `R_B` alone is sufficient: **every prime `p ∈ [19, 10⁸] \ {17}` has `R_B(p)` defined**. `R_A` is strictly redundant in range — every prime with `R_A` defined also has `R_B` defined.

**Observation 3.4** (smallest valid middle). Define `M_min(p)` as the smallest prime `M` for which `R_B(p)` is witnessed by `{3, M, p − 3 − M}`, and `M_sup(N) := max { M_min(p) : 19 ≤ p ≤ N }`.

| `N` | `M_sup(N)` |
|---|---:|
| `10⁶` | 397 |
| `10⁷` | 571 |
| `10⁸` | 1039 |

**We state this as an empirical window observation only.** We do not claim a uniform upper bound on `M_min(p)` as a function of `p`. The observed growth in the tested window is slow — `M_sup` grows far more slowly than `p` — which is why the verification algorithm runs in seconds at `N = 10⁸`.

**Structural remark 3.5** (the gap at 11 is shallow). Proposition 2.1 establishes `m_d<(11) = ∞` in the natural basis `{2, 3, 5, 7}`. If any one of the following is added to that basis as a first-class summand, the gap closes:

- `{1}` → `11 = 1 + 3 + 7`
- `{4}` → `11 = 2 + 4 + 5`
- `{9}` → `11 = 2 + 9`
- `{11}` → trivially

This illustrates that the `m_d<(11) = ∞` observation is a structural fact about the subset-sum landscape of `{2, 3, 5, 7}`, not an intrinsic property of 11 relative to any notion of number or primality. Analogous "shallow gap" observations apply to 17 (the quadruple `{2,3,5,7}` becomes a pair `{4,13}` if `4` is permitted as a summand).

## 4. Formal-power-series view

The sandbox's dynamic program admits a clean restatement in the language of formal power series, which may be useful for comparison to classical partition-theoretic objects.

**Definition 4.1** (distinct-subset generating function). Let `B` be a finite set of positive integers. The bivariate distinct-subset-sum generating function is

```
F_B(x, y) := ∏_{b ∈ B} (1 + y · x^b) ∈ ℤ[x, y].
```

Expansion gives `F_B(x, y) = Σ_{n, k} a_B(n, k) · x^n · y^k`, where `a_B(n, k)` counts distinct `k`-element subsets of `B` summing to `n`.

**Restatement of `m_d<(p)`:**

```
m_d<(p) = min { k ≥ 2 : [x^p y^k] F_{P ∩ [2, p−1]}(x, y) > 0 }
```

This is the minimum positive power of `y` for which the coefficient of `x^p` in `F_{primes<p}(x, y)` is nonzero. The verification algorithm of §2 is equivalent to computing this coefficient for each prime `p ≤ 10⁸`.

The univariate specialization `y = 1` gives `F_B(x, 1) = ∏_{b ∈ B}(1 + x^b)`, whose `x^n` coefficient is the number of distinct subsets of `B` summing to `n`. For `B = P`, this is OEIS A000586, the partition-into-distinct-primes count, whose asymptotics are studied in [Murthy-Brack-Bhaduri 2019] and [Gupta 1955]. **Our `m_d<(p)` is a minimum-arity refinement of that counting function restricted to prime targets.**

**Relation to the binomial theorem and Pascal's triangle.** The construction `F_B(x, y) = ∏_{b ∈ B} (1 + y · x^b)` is the **prime-weighted analog** of the standard binomial expansion `(1 + x)^n = ∏_{i=1}^{n} (1 + x) = Σ_{k} C(n, k) · x^k`. The standard Pascal's triangle arises from uniform weights (every factor is `(1 + x)`); our framework uses prime weights, with each prime `p_i` contributing the factor `(1 + y · x^{p_i})`. The coefficients of the bivariate expansion are therefore the **prime-weighted binomial coefficients**: each `[x^N y^k]` counts the number of `k`-element subsets of the basis `B` summing to `N`, generalising the standard `C(n, k)` (which counts `k`-element subsets of an `n`-element set with no sum constraint).

This places `m_d<` directly in the binomial-coefficient family of combinatorial objects. The classical primality-detection result in this family is **Lucas's theorem (1878)**: `C(p, k) ≡ 0 (mod p)` for `0 < k < p` if and only if `p` is prime, equivalently the `(1 + x)^p ≡ 1 + x^p (mod p)` "freshman's dream" identity that became the basis for the AKS primality test (Agrawal-Kayal-Saxena 2002). The natural question for our prime-weighted generating function — *"is there an analogous divisibility / mod-something theorem for the coefficients of `∏_q (1 + x^q)` over primes?"* — is a specific algebraic question we have not investigated and to which we do not know the answer. We flag it as a direction for specialists in the partition / quasimodular form literature.

We emphasize that `F_B(x, y)` in our setting is a **finite truncation** (`B` is `P ∩ [2, p−1]`) and the relevant objects are integer coefficients of finite polynomials. We do not invoke analytic continuation, and the analogies to classical infinite products below are at the level of shared vocabulary, not shared theorems.

## 5. Relationship to existing results

**Partition-theoretic approaches to primes (Craig, van Ittersum, Ono 2024).** The PNAS paper *Integer partitions detect the primes* establishes that primes satisfy certain algebraic identities in MacMahon-style partition functions. Their direction is *primality detection*: given an integer `n`, algebraic identities in partition functions reveal whether `n` is prime. Our `m_d<(p)` is in the complementary direction — *primality construction*: given a prime `p`, we ask for the minimum-arity distinct-prime decomposition using strictly smaller primes. Both works use generating-function-based partition objects as probes of primality; the specific technical frameworks differ (MacMahon partition identities vs. additive distinct-prime partition minimum).

**Distinct prime partitions.** The closest named counting object is `Q(n)`, the number of ways to write `n` as a sum of distinct primes (OEIS A000586). Classical: [Gupta 1955]. Modern asymptotic: [Murthy-Brack-Bhaduri 2019] via saddle-point / Laplace inversion methods. `Q(n)` differs from `m_d<(p)` in that it counts representations (not minimizing arity), is defined on all integers (not just primes), and allows parts equal to `n`. Gupta's and Murthy-Brack-Bhaduri's results give asymptotic density information; they do not directly give an existence theorem for decomposition-with-smaller-distinct-parts at prime targets.

**Schnirelmann density and the Hardy-Littlewood circle method.** Schnirelmann (1930s) established that primes form an additive basis of bounded order: every sufficiently large integer is a sum of at most `C` primes for an absolute constant `C`. This is an existence theorem; it does not preserve distinctness or the smaller-than-target condition, and it does not target prime inputs specifically. The Hardy-Littlewood circle method gives asymptotic lower bounds for representation counts in Goldbach- and Vinogradov-type problems by analyzing the oscillatory generating function `S(α) = Σ_{p ∈ P} e^{2πipα}` via major/minor arc decomposition. Our setting is in the conceptual neighborhood — both concern extracting arithmetic information from generating functions over primes — but the technical objects differ: we work with the discrete polynomial `F_{P ∩ [2, N]}(x, y)` over finite prime sets and integer coefficients, whereas the circle method works with continuous analytic generating functions on the unit interval. We do not invoke circle method results as implications; we note the shared neighborhood only as orientation.

**Vinogradov 1937 and Chen 1973.** Vinogradov's theorem states every sufficiently large odd integer is a sum of three primes (Helfgott 2013 closed the threshold gap). Chen's theorem (1973) gives every sufficiently large even integer as a sum of a prime and an almost-prime. Both are neighbors to our prime-target distinct-partition setting but do not enforce the distinctness and prime-target conditions simultaneously.

**What is not in the standard literature we surveyed.** We did not find `m_d<` or a structurally identical object named in the classical references above, the relevant OEIS sequences (A000586, A051034, A280245, A007504, A000607, A361365, A244640, A259301, A333259, A328524), or recent preprints on the arXiv math.NT archive that we identified. The simultaneous constraint combination — distinct summands, strictly smaller than target, prime target — appears to be a specific combinatorial setting that is adjacent to classical work but not directly covered by it. This absence is not a proof of novelty; it is the observation that motivates this note.

## 6. Open questions

1. Is `m_d<` a named object under a different convention or notation we have not surfaced?
2. Does Conjecture 3.2 follow as a corollary from standard sieve + circle-method arguments, appropriately distinctness-aware?
3. Does the observed `M_sup(N)` growth extend consistently beyond the tested window `N ≤ 10⁸`, and is there a classical heuristic that predicts its rate?
4. Does Gupta's or Murthy-Brack-Bhaduri's asymptotic for `Q(n)` extend to give a uniform existence result for distinct-prime decompositions of prime targets, with the "each summand strictly less than the target" restriction?

## 6b. Future directions and possible extensions

The sandbox built for this note admits many more rule mutations and framings than we examine in the main text. We list here a structured menu of directions that seem worth pursuing, each labeled by its distance from the main claim. **These are not results of this paper** — they are open questions and unexplored rule-system variants offered as signposts for future work or discussion.

### 6b.1. Empirical extensions (straightforward compute)

- **Extension to `N ≥ 10⁹`.** The direct verifier `verify_coverage.py` scales linearly in `N · (small-prime-search)` and runs at `N = 10⁸` in well under a minute. Extending to `N = 10⁹` or `10¹⁰` is tractable and would tighten the empirical window for Conjecture 3.2.
- **Direct count of `r_d(p − 3)`.** Computing the number of distinct Goldbach pairs of `p − 3` for every prime `p` up to some bound, with both parts strictly less than `p − 3` and neither equal to 3. This directly instruments the `R_B` rule's success margin.
- **Growth of `M_sup(N)`.** Sweeping `N` at more points to fit the empirical growth of the smallest-valid-middle supremum. Current data (`397, 571, 1039` at `10⁶, 10⁷, 10⁸`) is too sparse for a robust fit.
- **A000586 cross-validation.** For small prime `p`, compare our `ways_total_distinct(p)` against `A000586(p) − 1` (subtracting the trivial `{p}` partition). The two should agree by definition; confirming this is a literature sanity check.

### 6b.2. Structural rule mutations (new definitions, fast experiments)

- **Starter-set variants.** Changing the seed pool from `{2, 3}` to variants such as `{1, 2, 3}`, `{2, 3, 5, 7}`, or `{3, 4}` changes the axiomatic set in predictable ways. Empirically, the gap at 11 is *shallow*: it closes under any of the extensions `{1}`, `{4}`, `{9}`, or `{11}`, coming from distinct corners of arithmetic (identity, first square, square of second prime, the prime itself). This illustrates that the axiomatic event at 11 is a function of the basis choice, not intrinsic to 11.
- **Bounded-arity restrictions (`R_k` hierarchy).** Define `R_k(p)` as "`p` has a distinct decomposition of size exactly `k`." The coverage claim then becomes a statement about `R_2 ∪ R_3 ∪ R_4` covering the primes with a finite exceptional set. This is an equivalent phrasing of Conjecture 3.2 that makes the arity filter explicit.
- **Cooldown and charged rule modes.** If builders lock for `W` steps after use, or have finite "charges" consumed on use, the axiomatic set grows as the rules tighten. At our default `N = 500`, `cooldown W = 20` produces three axiomatic events `{11, 17, 41}`; `charged = 1` produces a larger sparse sequence. These are concrete "stricter" rule systems whose axiomatic sequences could be compared against OEIS.
- **Safety-net rule hierarchy.** A natural extension is to replace the finite enumerated fallback `R_0` with a *structural class* of reserve atoms (e.g., perfect squares, primorials, or twin pairs) invoked only when `R_A ∨ R_B` fails. This would produce a finer-grained regime partition than the current three-rule setup.

### 6b.3. Analytic and generating-function extensions

- **Analytic-continuation connections.** The distinct-subset generating function `F_P(x) = ∏_p (1 + x^p)` is a classical object related to the partition literature (Gupta 1955, Murthy-Brack-Bhaduri 2019). Its univariate asymptotic is studied via saddle-point methods; whether a minimum-arity refinement follows from these asymptotics is not established by the present note and would require a substantive analytic bridge we do not construct.
- **Distinctness-aware circle method.** The Hardy-Littlewood circle method provides asymptotics for unrestricted prime sums. A version that enforces pairwise distinctness via an inclusion-exclusion sieve step, applied to the even target `p − 3`, would directly attack `R_B`'s existence. We note this as a well-defined research direction but do not execute it.
- **Relation to the Riemann zeta function and Dirichlet L-functions.** The analytic theory of `ζ(s)` and its `L`-function generalizations, via the Euler product `ζ(s) = ∏_p (1 − p^{-s})^{-1}`, is the classical analytic context for prime-related additive questions. Values under analytic continuation — including `ζ(−1) = −1/12`, which appears in physics (Casimir effect, bosonic string critical dimension) as a finite residue of regularized divergent sums — are real mathematical objects, but they do not enter our discrete sandbox without an explicit analytic bridge we do not construct here.

### 6b.4. Heuristic and observational notes

- **Cramér-model threshold.** Under the Cramér random-prime heuristic, the expected count `E[ways_3(p)] ~ (π(p))^2 / log(p)` crosses the rough threshold "≥ 1 with margin" around `p ≈ 19`. This is empirically exactly where the axiomatic events in our sandbox stop — `m_d<(p) ∈ {2, 3}` from 19 onward. We note this alignment as consistent with classical heuristics; it is neither a proof nor an independent empirical claim.
- **MECE partition by `m_d<` value.** The classes `{P_∞, P_2, P_3, P_4, P_{≥5}}` are a mutually exclusive, collectively exhaustive partition of the prime set induced by `m_d<`. At `N = 10⁸` the classes have cardinalities `1, 440309, 5321139, 1, 0` respectively. This is a definitional consequence rather than a theorem, but it gives a clean language for stating Conjecture 3.2 as "`P_{≥4}` and `P_∞` are finite, specifically `{17}` and `{11}`."
- **Shared DoS pivot for twin-upper primes.** The trivial difference-of-squares representation `p = ((p+1)/2)² − ((p−1)/2)²` for an odd prime `p` has halves straddling `p/2`. Twin-upper primes `(p, p − 2)` share the DoS half `(p−1)/2`, a structural observation connecting the pair rule `R_A` to the classical Fermat-factorization characterization of primes. Our sandbox is complementary (additive) to this (multiplicative-in-disguise) classical view.

### 6b.5. Philosophical / foundational notes

We include this subsection because the sandbox's bottom-up constructive character suggests foundational framings that readers may find interesting, though none are defended as formal results here.

- **Constructive reading.** Every assertion our sandbox makes about a prime's decomposition is witnessed by a concrete distinct-prime multiset. This is what Brouwer-Bishop intuitionistic mathematics accepts as a constructive proof of existence at each specific prime. Our note offers no uniform constructive proof beyond the verified range; the constructive stance is a framing, not a claim.
- **Observer-relativity of the axiomatic set.** Different starter sets produce different axiomatic sequences (though they converge on the same final prime set). This is a computable illustration of the general principle that in construction-based definitions, "which objects are forced into existence" depends on the ambient rule system. We find this interesting but do not develop it formally.
- **Connection to reverse mathematics.** Questions of the form "which axioms are required to prove Conjecture 3.2?" live in the reverse-mathematics program (Friedman, Simpson). Determining the proof-theoretic strength of a distinctness-aware additive-basis covering claim is an open direction we do not pursue.

### 6b.6. Not pursued

Several framings emerged during the sandbox's development that we deliberately do *not* include in this note, because they either lack a concrete mathematical object to attach to or would require extensive additional work to formalize:

- Philosophical "dimensional perception" analogies (2D-beings-in-3D-space as metaphor for our additive framework).
- Metaphorical claims about the "directionality of infinity" in the absence of a formal ordinal-cardinal distinction.
- Quantum-mechanical observer metaphors for the axiomatic insertion step in the sandbox.

These emerged as motivations during the work but did not produce formal content defensible within the scope of the present note. We mention them here only to be transparent about the exploratory process; the interested reader is free to pursue any of them independently.

## 7. Code, data, and collaborator request

All code and data are open source at `[REPO URL]`. Key files:

- `game.py` — the main sandbox engine (incremental subset-sum dynamic program over the prime basis).
- `verify_coverage.py` — the fast sieve-based direct verifier used for the `N = 10⁸` results.
- `FORMAL_CONJECTURE.md` — technical memo with full definitions, notation, and the MECE partition (`P_∞, P_2, P_3, P_4`) underlying Conjecture 3.2.
- CSV outputs at various `N` for reproducibility.

The direct verifier `verify_coverage.py` runs at `N = 10⁸` in under 30 seconds on commodity hardware. Extending further is straightforward.

**Collaborator request.** The author is an independent researcher without formal training in analytic number theory. If the reader recognizes `m_d<(p)` as a named object, or if Conjecture 3.2 follows from a distinctness-aware application of classical sieve / Hardy-Littlewood / partition-asymptotic methods the author is unaware of, correspondence at `keeltremor@gmail.com` would be genuinely welcome. Extended empirical data, additional verification ranges, and related computations can be produced on request.

---

## References (to compile properly in final LaTeX)

- H. Gupta, *Partitions into distinct primes*, Proc. Nat. Acad. Sci. India, Sect. A, 25 (1955), 141–144.
- Gupta & Luthra, *Certain averages connected with partitions*, Res. Bull. Panjab Univ., 1957.
- W. Craig, J. van Ittersum, K. Ono, *Integer partitions detect the primes*, Proc. Natl. Acad. Sci. USA, 2024.
- K. Murthy, M. Brack, R. Bhaduri, *On the asymptotic distinct prime partitions of integers*, arXiv:1904.02776, 2019.
- I. M. Vinogradov, *Representation of an odd number as a sum of three primes*, 1937.
- H. A. Helfgott, *Major arcs for Goldbach's theorem*, 2013.
- L. G. Schnirelmann (1930s) on additive number theory.
- OEIS entries: A000586, A051034, A280245, A007504, A000607.
- T. Tao, *254A Notes 8: The Hardy-Littlewood circle method and Vinogradov's theorem*, blog, 2015.

---

*Draft v1, 2026-04-11. For author review. Apply final LaTeX compilation and facts check before arXiv submission.*
