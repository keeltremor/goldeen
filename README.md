# goldeen

[![DOI](https://zenodo.org/badge/1208686661.svg)](https://doi.org/10.5281/zenodo.19542143)

Computational explorations in number theory by an independent researcher.

**Keel Tremor** — `keeltremor@gmail.com`

---

## What's here

Take a prime $p$. What is the minimum number of pairwise distinct primes, each strictly less than $p$, that sum to $p$? Call this $m_d^<(p)$.

For every prime $p \leq 10^8$ (5,761,448 primes, verified directly in ~30 seconds):

- $m_d^<(11) = \infty$, uniquely. Provable by exhaustion: no subset of $\{2,3,5,7\}$ sums to 11.
- $m_d^<(17) = 4$, uniquely. Witnessed by $2+3+5+7$.
- $m_d^<(p) \in \{2, 3\}$ for every other prime in range.

That's the main observation. The constraint $M, L \geq 5$ with $M \neq L$ forces a minimum sum of 12, which explains why 11 and 17 are exceptional. Beyond $p = 19$ no further exceptions are observed.

**I don't know if this is a named object. I don't know if it's trivially reducible to something known. If it rings a bell, please tell me.**

---

## Update — 2026-04-13

**John Carlos Baez** (Mathstodon) suggested compressing this to one sentence:

> *Every prime except 2, 3, 11, and 17 is a sum of either 2 or 3 distinct primes, each strictly less than the target.*

That is equivalent to the $m_d^<(p) \in \{2, 3\}$ statement above. Posted on MathOverflow as a question for specialists: [mathoverflow.net/q/510180](https://mathoverflow.net/q/510180).

### Two OEIS sequences with the same prefix

If you searched OEIS for the literal prefix `2, 3, 11, 17` you would find these as the closest matches:

- **[A014092](https://oeis.org/A014092)** — "Numbers that are not the sum of 2 primes." Begins `1, 2, 3, 11, 17, 23, 27, 29, 35, 37, ...` (infinite)
- **[A025584](https://oeis.org/A025584)** — "Primes $p$ such that $p - 2$ is not prime." Begins `2, 3, 11, 17, 23, 29, 37, 41, 47, ...` (infinite, equivalent to "primes that are not the sum of two smaller primes")

Both of these capture the **2-summand case only** — they characterise the primes that are not $2 + (\text{smaller prime})$, which for odd primes means the non-twin-upper primes. This is an infinite set and well-known.

The conjecture in this repo is the **sharper** claim: allowing **3 distinct primes** as an alternative collapses the exception set from infinite to finite — just $\{2, 3, 11, 17\}$. The "or 3" disjunction is the substantive content. Equivalently, the minimum-cardinality function $m_d^<(p)$ satisfies $m_d^<(p) \leq 3$ for every prime $p \geq 19$, with $11$ ($m_d^< = \infty$) and $17$ ($m_d^< = 4$) the only exceptions below the threshold.

### Position relative to Murthy–Brack–Bhaduri (2019)

The most recent paper on OEIS A000586 (number of distinct-prime partitions of $n$) is [Murthy, Brack, Bhaduri, arXiv:1904.02776](https://arxiv.org/abs/1904.02776) (2019), *"On the asymptotic distinct prime partitions of integers."* They derive an improved asymptotic form for the **count** $Q(n)$ of distinct-prime partitions, verified numerically by V. Kotesovec to $n = 10^8$ using custom 8-byte arithmetic over 31 days of compute.

**Different question** from this repo's conjecture, which is about the **minimum cardinality** required for prime targets. Both projects reach $n = 10^8$ as their verification ceiling but extract different features of the same underlying object: Murthy–Brack–Bhaduri ask *how many* distinct-prime partitions $n$ has asymptotically; the conjecture here asks *what is the minimum number of summands needed* for prime $p$, and notes the finite exception structure $\{2, 3, 11, 17\}$.

---

## Read the paper

- **`goldeen_tldr.pdf`** — 2-page friendly summary
- **`goldeen_research_notes.pdf`** — 6-page full note with definitions, conjecture, and context

---

## Reproduce the main computation

```bash
python counting_game/verify_coverage.py --bound 100000000
```

Runs in about 10 seconds on a commodity machine. Outputs the full coverage verification and $M_{\min}$ histogram.

Independent brute-force checks of the core counts:

```bash
python -m pytest tests/test_core.py -q
```

A short record of the review run is in `RESULTS.md`.

---

## Verify the claims yourself

`VERIFICATION_PROMPTS.md` contains self-contained prompts for ChatGPT, Gemini, or any other LLM. Each prompt verifies a specific claim (the 11 = ∞ subset enumeration, the 17 = 4 uniqueness, the $R_B$ decompositions, the Hardy–Littlewood twin prime density match). Independent verification takes a few minutes per prompt.

---

## Also in the repo

Two other things I poked at along the way. Not the main event — included because they live in the same codebase.

- **Buildability landscape** (`buildability.py`, `signature_formula.py`, `residual_cross.py`) — the number of ordered factorisations $F(n)$ depends only on $n$'s exponent signature. Polynomial families $P_j$, $Q_m$ with generalised pentagonal sub-leading coefficients. Some of this is in Klazar–Luca (2007); whether the rest is novel is an open literature question I haven't closed.
- **GUE spacing test on Goldbach residuals** (`gue.py`, `gue_note_01.py`, `gue_note_02.py`, `gue_note_03.py`) — after subtracting Hardy–Littlewood and a primorial arithmetic comb, the Goldbach residual is indistinguishable from phase-randomised noise. Clean negative result. Locked protocol through Note 03.

---

## Honest posture

I'm not a number theorist. I got interested in primes, wrote code, found patterns, and wanted to ask people who actually know whether any of it is new or trivially known. The computation is solid. The framing is a question, not a claim.

If it's all well-known and I've been having fun in someone else's backyard, that's fine. I enjoyed the visit. A one-line pointer is worth more to me than encouragement.

---

## License

MIT. See `LICENSE`.
