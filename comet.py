"""Goldbach's comet: compute r(n) and compare to Hardy-Littlewood asymptotic.

Fast path uses numpy FFT convolution (O(N log N)). Falls back to naive O(N*pi(N))
if numpy is unavailable.
"""
from __future__ import annotations
import math
from pathlib import Path


def sieve(limit: int) -> list[int]:
    is_prime = bytearray(b"\x01") * (limit + 1)
    is_prime[0] = is_prime[1] = 0
    for i in range(2, int(limit**0.5) + 1):
        if is_prime[i]:
            is_prime[i * i :: i] = bytearray(len(is_prime[i * i :: i]))
    return [i for i, v in enumerate(is_prime) if v]


def sieve_mask(limit: int):
    is_prime = bytearray(b"\x01") * (limit + 1)
    is_prime[0] = is_prime[1] = 0
    for i in range(2, int(limit**0.5) + 1):
        if is_prime[i]:
            is_prime[i * i :: i] = bytearray(len(is_prime[i * i :: i]))
    return is_prime


def goldbach_r_fft(N: int):
    """r[n] for n in [0,N] via FFT self-convolution of prime indicator."""
    import numpy as np

    mask = sieve_mask(N)
    a = np.frombuffer(bytes(mask), dtype=np.uint8).astype(np.float64)
    size = 1
    while size < 2 * (N + 1):
        size *= 2
    A = np.fft.rfft(a, size)
    C = A * A
    c = np.fft.irfft(C, size)  # c[n] = # ordered (p,q) prime with p+q=n
    ordered = np.rint(c[: N + 1]).astype(np.int64)
    # unordered: (ordered + [n/2 prime])/2
    r = ordered.copy()
    for n in range(0, N + 1, 2):
        half = n // 2
        if half <= N and mask[half]:
            r[n] += 1
    r //= 2
    return r


def goldbach_r_naive(N: int) -> list[int]:
    primes = sieve(N)
    prime_set = set(primes)
    r = [0] * (N + 1)
    for n in range(4, N + 1, 2):
        count = 0
        for p in primes:
            if p > n // 2:
                break
            if (n - p) in prime_set:
                count += 1
        r[n] = count
    return r


def goldbach_r(N: int):
    try:
        return goldbach_r_fft(N)
    except ImportError:
        return goldbach_r_naive(N)


TWIN_PRIME_CONST = 0.6601618158468695  # C_2


def hardy_littlewood(n: int, primes_small: list[int]) -> float:
    if n < 4 or n % 2:
        return 0.0
    adj = 1.0
    m = n
    for p in primes_small:
        if p * p > m:
            break
        if m % p == 0:
            if p > 2:
                adj *= (p - 1) / (p - 2)
            while m % p == 0:
                m //= p
    if m > 2:
        adj *= (m - 1) / (m - 2)
    return 2 * TWIN_PRIME_CONST * n / (math.log(n) ** 2) * adj


def main(N: int = 100_000, out: Path | None = None) -> None:
    out = out or Path(__file__).parent / f"comet_{N}.png"
    print(f"sieving + counting r(n) up to N={N}...")
    r = goldbach_r(N)
    primes_small = sieve(int(N**0.5) + 1)

    evens = list(range(4, N + 1, 2))
    r_vals = [int(r[n]) for n in evens]
    hl_vals = [hardy_littlewood(n, primes_small) for n in evens]

    zeros = sum(1 for v in r_vals if v == 0)
    min_r = min(r_vals)
    min_n = evens[r_vals.index(min_r)]
    print(f"exceptional r(n)=0 in [4,{N}]: {zeros}")
    print(f"min r(n) = {min_r} at n = {min_n}")
    print(f"max r(n) = {max(r_vals)}")

    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed — skipping plot.")
        return

    fig, ax = plt.subplots(figsize=(12, 7))
    ax.scatter(evens, r_vals, s=0.3, alpha=0.4, label="r(n)")
    ax.plot(evens, hl_vals, color="red", lw=0.6, label="Hardy–Littlewood")
    ax.set_xlabel("n (even)")
    ax.set_ylabel("r(n)")
    ax.set_title(f"Goldbach's comet, n ≤ {N}")
    ax.legend()
    fig.tight_layout()
    fig.savefig(out, dpi=120)
    print(f"wrote {out}")


if __name__ == "__main__":
    import sys
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 100_000
    main(N)
