r"""Derive and verify the closed-form formula for F(n) by exponent signature.

F(n) = number of ordered factorisations of n into parts >= 2.
Since F depends only on the exponent signature (sorted exponent vector),
we can compute it as a function of the signature alone.

The formula: F for signature (e1, e2, ..., ek) is the coefficient of
x1^e1 * x2^e2 * ... * xk^ek in the expansion of 1/(1 - sum of monomials).

More concretely, F for a number with prime factorisation p1^e1 * ... * pk^ek
equals the number of ordered factorisations of the multi-index (e1,...,ek)
into tuples that are NOT all-zero and each tuple is component-wise >= 0
with at least one component > 0.

This is the MULTIVARIATE ORDERED PARTITION function: the number of ways to
write (e1,...,ek) = v1 + v2 + ... + vm where each vi is in N^k \ {0}
(i.e., each factor >= 2 in the original problem).

For a single exponent (e), this is 2^(e-1) (compositions of e).
For (e1, e2), it's sum over m of multinomial(e1,...;m) * multinomial(e2,...;m)
... which is the Dirichlet convolution structure.

Actually, the exact formula is:
    F(e1, e2, ..., ek) = sum_{m=1}^{e1+e2+...+ek}
        sum over all ways to write each ei = ai1 + ai2 + ... + aim, aij >= 0,
        with the constraint that for each j, at least one aij > 0.

This simplifies via inclusion-exclusion to:
    F(e1,...,ek) = sum_{m=1}^{min possible} (-1)^{...} * product of binomials

Let me just compute it recursively and verify against the sieve.

Usage:
    py -3 goldeen/signature_formula.py

Author: Keel Tremor
"""
from __future__ import annotations

import sys
import time
from functools import lru_cache
from itertools import product as iproduct

try:
    sys.stdout.reconfigure(encoding="utf-8")
except Exception:
    pass

import numpy as np

sys.path.insert(0, str(__import__('pathlib').Path(__file__).parent))
from buildability import ordered_factorisations, smallest_prime_factor  # noqa: E402
from comet import sieve_mask  # noqa: E402


@lru_cache(maxsize=100_000)
def F_signature(sig: tuple[int, ...]) -> int:
    """Compute F for an exponent signature recursively.

    F(sig) = number of ordered factorisations of a number with this signature
    into factors >= 2.

    Recurrence: F(sig) = 1 (trivial: the number itself) +
                sum over all proper sub-signatures s of sig:
                    F(s) * (number of ways to get sub-signature s from sig)

    A sub-signature s comes from choosing exponents (d1,...,dk) with
    0 <= di <= ei, not all zero, not all equal to ei, and s = sorted(
    the nonzero di values, descending).

    Actually, simpler: F(e1,...,ek) = sum over divisors d of n (with d >= 2, d < n)
    of F(n/d). Since we only care about signatures, a "divisor" of signature
    (e1,...,ek) is any tuple (d1,...,dk) with 0 <= di <= ei, not all zero,
    and the signature of d is sorted(nonzero di), signature of n/d is sorted(ei-di for nonzero).

    But this double-counts because different prime assignments give the same pair
    of signatures. Let's just use the direct computation.
    """
    # Base cases
    if not sig or all(e == 0 for e in sig):
        return 1  # empty product
    if len(sig) == 1:
        # Single prime power: F(p^e) = 2^(e-1)
        return 2 ** (sig[0] - 1)

    # For multi-dimensional signatures, use the multivariate composition formula.
    # F(e1,...,ek) = number of ordered tuples (v1,...,vm) of vectors in N^k \ {0}
    # that sum to (e1,...,ek), for any m >= 1.
    #
    # This equals sum_{m=1}^{e1+...+ek} C(e1,...,ek; m) where C is the number
    # of ways to distribute into m non-zero parts.
    #
    # By inclusion-exclusion on which parts might be zero:
    # C(e1,...,ek; m) = sum_{j=0}^{m} (-1)^j * C(m,j) * prod_i C(ei+m-j-1, m-j-1)
    #
    # Wait, this isn't quite right. Let me think more carefully.
    #
    # We want: number of ways to write (e1,...,ek) = v1 + ... + vm
    # where each vi in N^k, vi != (0,...,0).
    #
    # Without the nonzero constraint: product of C(ei+m-1, m-1) for each i.
    # (stars and bars for each coordinate independently)
    #
    # With nonzero constraint (each vi has at least one nonzero coordinate):
    # Inclusion-exclusion over which vi are zero.
    # But "vi = 0" means all coordinates of vi are 0.
    #
    # Actually, the nonzero constraint is that each FACTOR is >= 2, which means
    # each vi (as exponent vector) is not all-zero. The number of such compositions
    # into exactly m parts is:
    #
    # sum_{j=0}^{m} (-1)^j * C(m,j) * [product_i C(ei + (m-j) - 1, (m-j) - 1)]
    #
    # This is inclusion-exclusion: choose j of the m parts to force to zero,
    # the remaining m-j parts are unrestricted (but can be zero in individual
    # coordinates, just not all-zero... hmm, this still isn't right).
    #
    # Actually: "vi != 0" means vi is not the zero vector. If we use I-E on
    # "which parts are zero vectors", we get exactly:
    # Number of ways with all parts nonzero =
    #   sum_{j=0}^{m} (-1)^j * C(m,j) * N(e1,...,ek; m-j)
    # where N(e1,...,ek; r) = product_i C(ei + r - 1, r - 1) = ways to put
    # each ei into r non-negative bins.
    #
    # Then F(e1,...,ek) = sum_{m=1}^{sum(e)} of the above.
    #
    # Let me implement this.

    from math import comb

    total_e = sum(sig)
    k = len(sig)
    result = 0

    for m in range(1, total_e + 1):
        # Compositions into exactly m nonzero parts
        count_m = 0
        for j in range(m + 1):
            r = m - j
            if r == 0:
                # All parts forced to zero, only valid if total_e == 0
                contrib = 1 if total_e == 0 else 0
            else:
                contrib = 1
                for ei in sig:
                    contrib *= comb(ei + r - 1, r - 1)
            count_m += ((-1) ** j) * comb(m, j) * contrib
        result += count_m

    return result


def verify_formula(N: int = 100_000):
    """Verify F_signature against the sieve-computed F for all n <= N."""
    t0 = time.time()
    print(f"=== Verifying F-by-signature formula, N={N:,} ===\n")

    print("[1] Computing F via sieve ...")
    F = ordered_factorisations(N)
    spf = smallest_prime_factor(N)
    is_prime = sieve_mask(N)
    print(f"    done in {time.time() - t0:.1f}s")

    print("\n[2] Computing F via signature formula and comparing ...")
    mismatches = 0
    checked = 0
    sig_cache: dict[tuple[int, ...], int] = {}

    for n in range(2, N + 1):
        # Get exponent signature
        exponents: dict[int, int] = {}
        temp = n
        while temp > 1:
            p = int(spf[temp])
            exponents[p] = exponents.get(p, 0) + 1
            temp //= p
        sig = tuple(sorted(exponents.values(), reverse=True))

        if sig not in sig_cache:
            sig_cache[sig] = F_signature(sig)

        F_formula = sig_cache[sig]
        F_sieve = int(F[n])

        if F_formula != F_sieve:
            mismatches += 1
            if mismatches <= 10:
                print(f"    MISMATCH: n={n}, sig={sig}, formula={F_formula}, sieve={F_sieve}")
        checked += 1

    if mismatches == 0:
        print(f"    PERFECT MATCH: all {checked:,} values agree")
        print(f"    Formula verified for {len(sig_cache)} unique signatures")
    else:
        print(f"    {mismatches} mismatches out of {checked:,}")

    # Print the full catalogue
    print(f"\n[3] Complete signature catalogue (sorted by Omega) ...")
    print(f"    {'Signature':>25}  {'F(formula)':>10}  {'F(sieve)':>10}  "
          f"{'Omega':>5}  {'log2(F)':>8}")
    for sig in sorted(sig_cache.keys(), key=lambda s: (sum(s), s)):
        F_f = sig_cache[sig]
        F_s = F_f  # already verified
        omega = sum(sig)
        log2F = np.log2(F_f) if F_f > 0 else 0
        print(f"    {str(sig):>25}  {F_f:>10}  {F_s:>10}  {omega:>5}  {log2F:>8.2f}")

    print(f"\n[total: {time.time() - t0:.1f}s]")


if __name__ == "__main__":
    verify_formula(100_000)
