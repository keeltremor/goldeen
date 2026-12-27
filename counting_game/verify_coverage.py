"""Direct verification of Conjecture 2.1 (C1''') from FORMAL_CONJECTURE.md.

For every prime p in [19, N], explicitly check:
  R_A:  p - 2 is prime
  R_B:  there exist primes M, L with 5 <= M < L, M + L = p - 3,
        and all of {3, M, L} pairwise distinct

Report:
  - joint failure set (primes where neither R_A nor R_B holds)
  - smallest valid M per prime in R_B (when R_B holds)
  - supremum of M_min over all primes
  - regime counts

This is a direct test of the coverage conjecture, independent of the
sandbox's canonical-sample selection. It does NOT require the full
incremental DP — just a sieve of Eratosthenes and a small-prime loop.

Runtime: ~1 minute for N = 10^7 on a commodity laptop.
"""

from __future__ import annotations

import argparse
import time
from pathlib import Path


def sieve(n: int) -> bytearray:
    """Return a bytearray s of length n+1 where s[i] iff i is prime."""
    s = bytearray(b"\x01") * (n + 1)
    if n >= 0:
        s[0] = 0
    if n >= 1:
        s[1] = 0
    if n < 2:
        return s
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i :: i] = b"\x00" * len(s[i * i :: i])
    return s


def verify(bound: int) -> dict:
    t0 = time.time()
    is_p = sieve(bound)
    primes = [i for i in range(2, bound + 1) if is_p[i]]
    t_sieve = time.time() - t0
    print(f"[sieve] N={bound}, primes={len(primes)}, t={t_sieve:.1f}s")

    # small prime list for R_B middle loop (M >= 5)
    small_primes = [p for p in primes if p >= 5 and p < bound // 2]

    t1 = time.time()
    r_a_count = 0
    r_b_count = 0
    both_count = 0
    only_a_count = 0
    only_b_count = 0
    joint_failures: list[int] = []
    m_min_supremum = 0
    m_min_supremum_prime = 0
    m_min_hist: dict[int, int] = {}

    finite_exceptional = {11, 17}  # handled by R_0; excluded from the "p >= 19" test

    for p in primes:
        if p < 19:
            continue
        if p in finite_exceptional:
            continue

        # R_A: is p - 2 prime?
        has_ra = (p - 2 >= 2) and is_p[p - 2]

        # R_B: does any prime M with 5 <= M < (p-3)/2 satisfy (p-3-M) prime
        #      and L = p-3-M > M and L != 3, M != 3 (automatic since M >= 5)?
        target_minus_3 = p - 3
        if target_minus_3 < 10:  # need at least M=5 and L>5
            has_rb = False
            m_found = None
        else:
            has_rb = False
            m_found = None
            for M in small_primes:
                if M < 5:
                    continue
                if 2 * M >= target_minus_3:  # need L > M, so M < (p-3)/2
                    break
                L = target_minus_3 - M
                if L >= 2 and L <= bound and is_p[L] and L != 3 and L != M:
                    has_rb = True
                    m_found = M
                    break

        if has_ra and has_rb:
            both_count += 1
        elif has_ra:
            only_a_count += 1
        elif has_rb:
            only_b_count += 1
        else:
            joint_failures.append(p)

        if has_ra:
            r_a_count += 1
        if has_rb:
            r_b_count += 1
            if m_found is not None:
                if m_found > m_min_supremum:
                    m_min_supremum = m_found
                    m_min_supremum_prime = p
                m_min_hist[m_found] = m_min_hist.get(m_found, 0) + 1

    t_verify = time.time() - t1
    total_checked = sum(1 for p in primes if p >= 19 and p not in finite_exceptional)

    print(f"[verify] t={t_verify:.1f}s")
    print()
    print(f"=== COVERAGE VERIFICATION: primes in [19, {bound}] \\ {{11,17}} ===")
    print(f"  total primes tested:      {total_checked}")
    print(f"  R_A holds (p-2 prime):    {r_a_count}  ({100*r_a_count/total_checked:.3f}%)")
    print(f"  R_B holds (3-anchor tri): {r_b_count}  ({100*r_b_count/total_checked:.3f}%)")
    print(f"  both A and B:             {both_count}")
    print(f"  only A:                   {only_a_count}")
    print(f"  only B:                   {only_b_count}")
    print(f"  joint failures:           {len(joint_failures)}")
    if joint_failures:
        print(f"  **** JOINT FAILURE SET (first 30): {joint_failures[:30]} ****")
    print()
    print(f"M_min supremum (largest smallest-M needed in R_B):")
    print(f"  supremum = {m_min_supremum}  attained at prime {m_min_supremum_prime}")
    print()
    print(f"M_min histogram (smallest-M frequency, top 15):")
    for M, cnt in sorted(m_min_hist.items())[:15]:
        pct = 100 * cnt / r_b_count if r_b_count > 0 else 0
        print(f"  M={M:>5d}  primes={cnt:>10d}  ({pct:5.2f}%)")
    # Also show top-20 most common M values
    print()
    print(f"M_min most common values (top 20):")
    for M, cnt in sorted(m_min_hist.items(), key=lambda x: -x[1])[:20]:
        pct = 100 * cnt / r_b_count if r_b_count > 0 else 0
        print(f"  M={M:>5d}  primes={cnt:>10d}  ({pct:5.2f}%)")

    return dict(
        bound=bound,
        total_checked=total_checked,
        r_a_count=r_a_count,
        r_b_count=r_b_count,
        both_count=both_count,
        joint_failures=joint_failures,
        m_min_supremum=m_min_supremum,
        m_min_supremum_prime=m_min_supremum_prime,
        m_min_hist=m_min_hist,
    )


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bound", type=int, default=10_000_000)
    args = ap.parse_args()
    verify(args.bound)


if __name__ == "__main__":
    main()
