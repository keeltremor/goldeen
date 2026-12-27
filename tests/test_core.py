"""Independent brute-force checks of the core number-theory calculations."""
from __future__ import annotations

import math
import sys
from functools import lru_cache
from itertools import combinations
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "counting_game"))

from buildability import ordered_factorisations, smallest_prime_factor
from comet import (
    TWIN_PRIME_CONST,
    goldbach_r_fft,
    goldbach_r_naive,
    hardy_littlewood,
    hardy_littlewood_upto,
    sieve,
    sieve_mask,
)
from game import SubsetSumDP, first_decomposition, run
from signature_formula import F_signature
from verify_coverage import sieve as coverage_sieve
from verify_coverage import verify


def is_prime_trial(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    i = 3
    while i * i <= n:
        if n % i == 0:
            return False
        i += 2
    return True


def primes_upto(n: int) -> list[int]:
    return [i for i in range(2, n + 1) if is_prime_trial(i)]


def goldbach_unordered_brute(N: int) -> list[int]:
    primes = primes_upto(N)
    prime_set = set(primes)
    r = [0] * (N + 1)
    for n in range(4, N + 1):
        count = 0
        for p in primes:
            if p > n // 2:
                break
            if (n - p) in prime_set:
                count += 1
        r[n] = count
    return r


@lru_cache(None)
def ordered_factorisations_brute(n: int) -> int:
    if n <= 0:
        return 0
    if n == 1:
        return 1
    total = 1  # n itself
    for d in range(2, n):
        if n % d == 0:
            total += ordered_factorisations_brute(n // d)
    return total


def exponent_signature(n: int) -> tuple[int, ...]:
    if n <= 1:
        return ()
    exps: dict[int, int] = {}
    x = n
    p = 2
    while p * p <= x:
        while x % p == 0:
            exps[p] = exps.get(p, 0) + 1
            x //= p
        p += 1 if p == 2 else 2
    if x > 1:
        exps[x] = exps.get(x, 0) + 1
    return tuple(sorted(exps.values(), reverse=True))


def md_lt(p: int) -> tuple[int | None, tuple[int, ...] | None]:
    smaller = [q for q in primes_upto(p - 1)]
    for k in range(2, len(smaller) + 1):
        for comb in combinations(smaller, k):
            if sum(comb) == p:
                return k, comb
        if k >= 6:
            break
    return None, None


def hl_brute(n: int) -> float:
    if n < 4 or n % 2:
        return 0.0
    adj = 1.0
    m = n
    p = 2
    while p * p <= m:
        if m % p == 0:
            if p > 2:
                adj *= (p - 1) / (p - 2)
            while m % p == 0:
                m //= p
        p += 1 if p == 2 else 2
    if m > 2:
        adj *= (m - 1) / (m - 2)
    return TWIN_PRIME_CONST * n / (math.log(n) ** 2) * adj


def test_sieve_matches_trial_division():
    N = 500
    expected = primes_upto(N)
    assert sieve(N) == expected
    mask = sieve_mask(N)
    assert [i for i, v in enumerate(mask) if v] == expected
    cov = coverage_sieve(N)
    assert [i for i in range(N + 1) if cov[i]] == expected


def test_goldbach_fft_matches_naive_and_brute():
    N = 400
    brute = goldbach_unordered_brute(N)
    naive = goldbach_r_naive(N)
    fft = goldbach_r_fft(N)
    assert naive == brute
    assert [int(fft[n]) for n in range(N + 1)] == brute
    # Known small values, unordered
    assert brute[4] == 1  # 2+2
    assert brute[10] == 2  # 3+7, 5+5
    assert brute[9] == 1  # 2+7
    assert brute[11] == 0
    assert brute[100] == 6


def test_hardy_littlewood_matches_bruteforce_and_vectorized():
    N = 300
    primes_small = sieve(int(N**0.5) + 1)
    vec = hardy_littlewood_upto(N)
    for n in range(N + 1):
        scalar = hardy_littlewood(n, primes_small)
        brute = hl_brute(n)
        assert scalar == pytest.approx(brute)
        assert float(vec[n]) == pytest.approx(brute)


def test_unordered_r_over_hl_near_one():
    N = 20_000
    r = goldbach_r_fft(N)
    hl = hardy_littlewood_upto(N)
    ratios = [int(r[n]) / float(hl[n]) for n in range(1000, N + 1, 2)]
    mean = float(np.mean(ratios))
    # Finite-N Goldbach counts sit a bit above the asymptotic; they should
    # not sit near 1/2, which is what an ordered/unordered mismatch produces.
    assert 1.05 < mean < 1.45


def test_ordered_factorisations_match_bruteforce():
    N = 120
    F = ordered_factorisations(N)
    for n in range(1, N + 1):
        assert int(F[n]) == ordered_factorisations_brute(n)
    assert int(F[12]) == 8
    assert int(F[18]) == 8
    assert int(F[8]) == 4
    assert int(F[24]) == 20
    assert int(F[48]) == 48


def test_signature_formula_matches_sieve():
    N = 2000
    F = ordered_factorisations(N)
    spf = smallest_prime_factor(N)
    for n in range(2, N + 1):
        exps: dict[int, int] = {}
        x = n
        while x > 1:
            p = int(spf[x])
            exps[p] = exps.get(p, 0) + 1
            x //= p
        sig = tuple(sorted(exps.values(), reverse=True))
        assert F_signature(sig) == int(F[n])
        assert F_signature(exponent_signature(n)) == int(F[n])


def test_polynomial_families_p0_p1_p2():
    for k in range(1, 7):
        assert F_signature((k,)) == 2 ** (k - 1)
        sig = tuple(sorted((k, 1), reverse=True))
        assert F_signature(sig) == (k + 2) * 2 ** (k - 1)
        sig2 = tuple(sorted((k, 2), reverse=True))
        p2 = (k * k + 7 * k + 8) / 2
        assert F_signature(sig2) == p2 * 2 ** (k - 1)


def test_md_lt_small_primes():
    expected = {
        5: 2,
        7: 2,
        11: None,
        13: 2,
        17: 4,
        19: 2,
        23: 3,
        29: 3,
        31: 2,
    }
    for p, k in expected.items():
        got, witness = md_lt(p)
        assert got == k
        if p == 17:
            assert witness == (2, 3, 5, 7)
        if p == 11:
            assert witness is None


def test_eleven_subset_sums_exclude_eleven():
    base = [2, 3, 5, 7]
    sums = set()
    for k in range(2, 5):
        for comb in combinations(base, k):
            sums.add(sum(comb))
    assert sums == {5, 7, 8, 9, 10, 12, 14, 15, 17}
    assert 11 not in sums


def test_coverage_rules_match_bruteforce_small_bound():
    bound = 400
    result = verify(bound)
    assert result["joint_failures"] == []
    primes = primes_upto(bound)
    is_p = set(primes)
    r_b = 0
    for p in primes:
        if p < 19:
            continue
        target = p - 3
        found = False
        for M in primes:
            if M < 5:
                continue
            if 2 * M >= target:
                break
            L = target - M
            if L > M and L in is_p:
                found = True
                break
        assert found, f"R_B failed at p={p}"
        r_b += 1
    assert result["r_b_count"] == r_b
    assert result["total_checked"] == r_b


def test_counting_game_dp_matches_bruteforce_subset_counts():
    limit = 60
    rows = run(limit, mode="distinct", max_arity=6)
    by_n = {r.n: r for r in rows}
    assert by_n[11].status == "axiomatic"
    assert by_n[17].min_arity == 4
    assert by_n[17].sample == (2, 3, 5, 7)
    for n in range(5, limit + 1):
        smaller = primes_upto(n - 1)
        w2 = sum(1 for a, b in combinations(smaller, 2) if a + b == n)
        w3 = sum(1 for comb in combinations(smaller, 3) if sum(comb) == n)
        row = by_n[n]
        if row.is_prime:
            assert row.ways_2 == w2
            assert row.ways_3 == w3
            k, _ = md_lt(n)
            if k is None:
                assert row.status == "axiomatic"
            else:
                assert row.status == "builder"
                assert row.min_arity == k


def test_subset_sum_dp_add_remove_roundtrip():
    dp = SubsetSumDP(30, 4)
    builders = [2, 3, 5, 7, 11]
    for b in builders:
        dp.add(b)
    before = dp.ways(20)
    dp.add(13)
    dp.remove(13)
    assert dp.ways(20) == before
    # 20 = 3+5+12 no; 2+7+11, 3+5+12 invalid, 2+5+13, 2+7+11
    brute = sum(1 for comb in combinations(builders, 3) if sum(comb) == 20)
    assert before[3] == brute


def test_first_decomposition_finds_known_witnesses():
    active = {2, 3, 5, 7, 11, 13}
    assert first_decomposition(17, active, 4) == (2, 3, 5, 7)
    assert first_decomposition(19, active | {17}, 2)[0] + first_decomposition(19, active | {17}, 2)[1] == 19
    triple = first_decomposition(23, active | {17, 19}, 3)
    assert sum(triple) == 23
    assert len(set(triple)) == 3
