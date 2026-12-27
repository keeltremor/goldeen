# Verification prompts for independent checking

Give these to ChatGPT, Gemini, or any other LLM to get independent verification of the key claims. Each prompt is self-contained.

---

## Prompt 1: Check m_d<(11) = infinity (the finite proof)

```
I'm checking a claim in a number theory note. The claim is:

"The prime 11 cannot be written as a sum of 2 or more pairwise distinct primes, each strictly less than 11."

The primes less than 11 are {2, 3, 5, 7}. Please enumerate ALL subsets of {2, 3, 5, 7} with 2 or more elements, compute their sums, and confirm whether 11 appears among the sums.

Show every subset and its sum explicitly.
```

**Expected answer:** 11 subsets of size >= 2. Sums are {5, 7, 8, 9, 10, 12, 14, 15, 17}. 11 is NOT among them. Claim confirmed.

---

## Prompt 2: Check m_d<(17) = 4 (unique witness)

```
I'm checking a claim about the prime 17. The claim is:

"17 is the unique prime p <= 10^8 where the minimum number of pairwise distinct smaller primes summing to p is exactly 4. The unique witness is 17 = 2 + 3 + 5 + 7."

Part A: Verify that no 2-element subset of {2, 3, 5, 7, 11, 13} sums to 17 where both elements are prime and distinct.

Part B: Verify that no 3-element subset of {2, 3, 5, 7, 11, 13} (all primes, all distinct, all < 17) sums to 17.

Part C: Verify that the 4-element subset {2, 3, 5, 7} sums to 17.

Part D: Is there any other 4-element subset of primes less than 17 that sums to 17?

Show all work.
```

**Expected answer:**
- Part A: Pairs summing to 17 would need (p, 17-p) both prime. Check: 17-2=15(not prime), 17-3=14(not), 17-5=12(not), 17-7=10(not), 17-11=6(not), 17-13=4(not). No pairs work.
- Part B: Triples. Need three distinct primes from {2,3,5,7,11,13} summing to 17. Enumerate: 2+3+5=10, 2+3+7=12, 2+3+11=16, 2+3+13=18, 2+5+7=14, 2+5+11=18, 2+7+11=20, 3+5+7=15, 3+5+11=19, 3+7+11=21, 5+7+11=23, etc. None equal 17. **Wait — 2+3+12 no... let me be careful.** The correct check: 2+3+5=10, 2+3+7=12, 2+3+11=16, 2+3+13=18, 2+5+7=14, 2+5+11=18, 2+5+13=20, 2+7+11=20, 2+7+13=22, 2+11+13=26, 3+5+7=15, 3+5+11=19, 3+5+13=21, 3+7+11=21, 3+7+13=23, 3+11+13=27, 5+7+11=23, 5+7+13=25, 5+11+13=29, 7+11+13=31. None equal 17.
- Part C: 2+3+5+7 = 17. Yes.
- Part D: Other 4-subsets of {2,3,5,7,11,13}: any containing 11 or 13 would exceed 17. So {2,3,5,7} is unique.

---

## Prompt 3: Check the R_B rule logic

```
A number theory note defines a rule R_B for covering primes:

"R_B(p) is defined iff there exist primes M, L with 5 <= M < L < p, M + L = p - 3, and {3, M, L} are pairwise distinct."

In other words: can we write p = 3 + M + L where M and L are distinct primes, both >= 5, both < p, and M < L?

Please check R_B for these primes:
- p = 19: is there M >= 5 prime with L = 19-3-M prime, L > M, L < 19?
- p = 23: same check
- p = 29: same check
- p = 31: same check
- p = 37: same check

For each, find the smallest valid M.
```

**Expected answers:**
- p=19: p-3=16. M=5, L=11. Both prime, 5<11<19. R_B defined. M_min=5.
- p=23: p-3=20. M=7, L=13. Both prime, 7<13<23. R_B defined. M_min=7. (M=5 gives L=15, not prime)
- p=29: p-3=26. M=7, L=19. Both prime. R_B defined. M_min=7. (M=5 gives L=21, not prime)
- p=31: p-3=28. M=5, L=23. Both prime. R_B defined. M_min=5.
- p=37: p-3=34. M=5, L=29. Both prime. R_B defined. M_min=5.

---

## Prompt 4: Check the subset-sum argument for why only {2,3} are needed as anchors

```
In a computational study of distinct-prime partitions of primes, the author observes:

"For every prime p in [19, 10^8], p can be written as a sum of either 2 or 3 distinct smaller primes. When 3 parts are needed, the decomposition always takes the form p = 3 + M + L where M, L are distinct primes >= 5."

Question 1: Why would anchor 3 work universally? Heuristically, if p-3 is even (which it is when p is odd and >= 5, since p-3 is even), then by Goldbach's conjecture p-3 should be expressible as a sum of two primes. If those two primes are both >= 5 and distinct, then R_B works.

Question 2: When would R_B FAIL? It fails when:
(a) p-3 has no Goldbach representation at all (would violate Goldbach), OR
(b) every Goldbach pair (a, b) with a+b = p-3 has a=3 or b=3 or a=b or a < 5 or b < 5

Is condition (b) plausible for large p? Please reason about why or why not, using the Hardy-Littlewood asymptotic for Goldbach representations.
```

**Expected answer:** Hardy-Littlewood predicts r_2(n) ~ 2*C_2 * n/log(n)^2 Goldbach pairs for even n. For n = p-3 with p large, this grows without bound. The fraction of pairs involving the prime 3 specifically is at most 1 (the pair (3, p-6) if p-6 is prime). Since total pairs grow as n/log(n)^2, the probability that ALL pairs involve 3 or have a=b shrinks to zero. So R_B failure at large p is heuristically impossible — but this is a heuristic, not a proof.

---

## Prompt 5: Check the buildability signature claim

```
Define F(n) = the number of ordered factorisations of n into factors >= 2. For example:
- F(1) = 1 (empty product)
- F(p) = 1 for any prime p (only factorisation is p itself)
- F(p^2) = 2 (p^2 and p*p)
- F(12) = F(2^2 * 3) = ? 

Please compute F(12) by listing all ordered factorisations of 12 into factors >= 2:
12, 2*6, 6*2, 3*4, 4*3, 2*2*3, 2*3*2, 3*2*2

That gives F(12) = 8.

Now compute F(18) = F(2 * 3^2) by listing all ordered factorisations of 18 into factors >= 2.

The claim is: F(12) = F(18) = 8, because both have the same exponent signature (2,1) — one prime squared times another prime. Verify this.

Then check: F(p^3) for any prime p. The claim is F(p^3) = 4. List all ordered factorisations of 8 = 2^3 to verify.
```

**Expected answer:**
- F(18): 18, 2*9, 9*2, 3*6, 6*3, 2*3*3, 3*2*3, 3*3*2 = 8. Matches F(12).
- F(8): 8, 2*4, 4*2, 2*2*2 = 4. Confirmed F(p^3) = 4.

---

## Prompt 6: Check the polynomial family P_j (ordered factorisations)

```
The number of ordered factorisations F(n) of n into parts >= 2 is known to depend only on the exponent signature of n. For prime powers, F(p^k) = 2^(k-1).

A researcher claims: for numbers of the form p^k * q^j (two distinct primes), F can be written as:

F(p^k * q^j) = P_j(k) * 2^(k-1)

where P_j is a polynomial in k of degree j.

Specifically:
- P_0(k) = 1 (just p^k, no second prime)
- P_1(k) = k + 2
- P_2(k) = (k^2 + 7k + 8) / 2

Please verify by computing F(p^k * q) for k = 1,2,3,4 (i.e., F(pq), F(p^2*q), F(p^3*q), F(p^4*q)) using small primes (e.g., p=2, q=3), and check that F = (k+2) * 2^(k-1).

- k=1: F(6) should be (1+2)*2^0 = 3. Factorisations of 6: {6, 2*3, 3*2} = 3. Correct.
- k=2: F(12) should be (2+2)*2^1 = 8. We already know F(12) = 8. Correct.
- k=3: F(24) should be (3+2)*2^2 = 20. Please list all ordered factorisations of 24.
- k=4: F(48) should be (4+2)*2^3 = 48. Please list or count all ordered factorisations of 48.

The researcher also notes that P_0, P_1, P_2 appear in Klazar and Luca's work on ordered factorisations, but P_3 and beyond, plus a second family Q_m for signatures (k, 1, 1, ..., 1), appear to be novel. The sub-leading coefficient of P_j follows the pattern j(3j+1)/2 (generalized pentagonal numbers).

Please verify P_1 and P_2 and comment on whether this polynomial family framework is known in the literature.
```

---

## Prompt 7: Sanity check — is m_d< a named object?

```
I'm looking for a specific number-theoretic function that may already have a name.

Definition: For a prime p, let m_d<(p) be the minimum number of pairwise distinct primes, each strictly less than p, whose sum equals p. If no such set exists, m_d<(p) = infinity.

Key properties:
- m_d<(11) = infinity (provable by finite enumeration)
- m_d<(17) = 4 (unique: 2+3+5+7)
- m_d<(p) is in {2,3} for all primes 19 <= p <= 10^8

Three simultaneous constraints distinguish this from known functions:
1. Distinct summands (not A051034 which allows repetition)
2. All summands strictly less than target (not A000586 which allows the trivial partition p=p)
3. Target is prime (not the general-integer partition problem)

Is this function named in the literature? Relevant OEIS sequences to check: A000586, A051034, A280245, A000607, A361365, A244640. Also check Craig-van Ittersum-Ono (PNAS 2024), Gupta (1955), Murthy-Brack-Bhaduri (2019).
```

---

## Prompt 8: Check the Hardy-Littlewood twin prime density match

```
A computational study reports:

"The fraction of primes p <= N with m_d<(p) = 2 (i.e., primes p where p-2 is also prime — 'twin-upper' primes) matches the Hardy-Littlewood prediction."

The data:
- At N = 10^6: observed 10.4% of primes have p-2 prime
- At N = 10^7: observed 8.87%
- At N = 10^8: observed 7.64%

The Hardy-Littlewood twin prime conjecture predicts the density of twin primes among primes up to N is approximately 2*C_2 / ln(N), where C_2 ≈ 0.6602 is the twin prime constant.

Please compute 2*C_2/ln(N) for N = 10^6, 10^7, 10^8 and compare to the observed values. Do they match within reasonable error?
```

**Expected answer:**
- N=10^6: 2*0.6602/ln(10^6) = 1.3204/13.816 = 9.56%. Observed 10.4%. Reasonable.
- N=10^7: 1.3204/16.118 = 8.19%. Observed 8.87%. Reasonable.
- N=10^8: 1.3204/18.421 = 7.17%. Observed 7.64%. Reasonable.

Match is good, with the observed slightly above predicted (expected — the asymptotic undercounts at finite N).
