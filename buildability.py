"""Buildability landscape — ordered factorisation counts and prime residuals.

F(n) = number of ordered factorisations of n into factors >= 2.
b(n) = F(n) - 1 = "non-trivial buildability". b(prime) = 0, b(composite) >= 1.

Analyses:
  - Distribution of b(n), density of zeros (primes)
  - Neighbor buildability: b(p-1), b(p+1) for primes p
  - Prime power structure: F at p^k for k = 2,3,4,5 — how the base primes
    build towers, and whether power transitions carry signals
  - Buildability by residue class mod 6
  - Unique factor signatures: composites whose factorisation uses rare primes
  - Growth rate of F(n)

Usage:
    py -3 goldeen/buildability.py --limit 100000
    py -3 goldeen/buildability.py --limit 1000000 --csv goldeen/out/buildability_1M.csv

Author: Keel Tremor
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

try:
    sys.stdout.reconfigure(encoding="utf-8")
except Exception:
    pass

import numpy as np

SCRIPT_DIR = Path(__file__).parent
sys.path.insert(0, str(SCRIPT_DIR))
from comet import sieve, sieve_mask  # noqa: E402


def ordered_factorisations(N: int) -> np.ndarray:
    """Compute F(n) for n in [0, N].

    F(n) = number of ordered factorisations of n into factors >= 2.
    F(1) = 1 (empty product). F(prime) = 1. F(4) = 2, F(6) = 3, F(12) = 8.

    Sieve-style DP: process n in order, propagate F[n] to all multiples.
    """
    F = np.zeros(N + 1, dtype=np.int64)
    F[1] = 1
    for n in range(2, N + 1):
        F[n] += 1  # trivial factorisation (n by itself)
        for m in range(2 * n, N + 1, n):
            F[m] += F[n]
    return F


def smallest_prime_factor(N: int) -> np.ndarray:
    """SPF sieve: spf[n] = smallest prime factor of n, for n in [0, N]."""
    spf = np.arange(N + 1, dtype=np.int32)
    spf[0] = spf[1] = 0
    for i in range(2, int(N**0.5) + 1):
        if spf[i] == i:  # i is prime
            for j in range(i * i, N + 1, i):
                if spf[j] == j:
                    spf[j] = i
    return spf


def full_factorisation(n: int, spf: np.ndarray) -> list[int]:
    """Return sorted prime factors of n (with multiplicity)."""
    factors = []
    while n > 1:
        p = int(spf[n])
        factors.append(p)
        n //= p
    return factors


def omega(n: int, spf: np.ndarray) -> int:
    """Number of distinct prime factors."""
    seen = set()
    while n > 1:
        p = int(spf[n])
        seen.add(p)
        n //= p
    return len(seen)


def largest_prime_factor(n: int, spf: np.ndarray) -> int:
    """Largest prime factor of n."""
    lpf = 1
    while n > 1:
        p = int(spf[n])
        lpf = p
        n //= p
    return lpf


def analyze(N: int, csv_path: str | None = None):
    t0 = time.time()
    print(f"=== Buildability landscape, N = {N:,} ===\n")

    print("[1] Computing ordered factorisations F(n) ...")
    t1 = time.time()
    F = ordered_factorisations(N)
    print(f"    done in {time.time() - t1:.1f}s")

    b = F.copy()
    b[2:] -= 1  # b[prime] = 0

    print(f"    F[1]={F[1]}, F[2]={F[2]}, F[3]={F[3]}, F[4]={F[4]}, "
          f"F[6]={F[6]}, F[12]={F[12]}, F[360]={F[360]}")
    print(f"    b[4]={b[4]}, b[6]={b[6]}, b[12]={b[12]}, b[360]={b[360]}")

    print("\n[2] Sieving primes + SPF ...")
    is_prime = sieve_mask(N)
    primes = [p for p in range(2, N + 1) if is_prime[p]]
    spf = smallest_prime_factor(N)
    print(f"    {len(primes):,} primes up to {N:,}")

    # --- [3] Basic distribution ---
    print(f"\n[3] Buildability distribution ...")
    b_vals = b[2:]
    zeros = int(np.sum(b_vals == 0))
    ones = int(np.sum(b_vals == 1))
    twos = int(np.sum(b_vals == 2))
    print(f"    b=0 (primes):     {zeros:,}  ({100*zeros/(N-1):.2f}%)")
    print(f"    b=1 (p^2 only):   {ones:,}")
    print(f"    b=2 (p*q, p!=q):  {twos:,}")
    print(f"    max b(n): b({np.argmax(b)}) = {b.max():,}")

    # --- [4] Neighbor buildability ---
    print(f"\n[4] Neighbor buildability of primes ...")
    nb_list, na_list = [], []
    for p in primes:
        if p >= 3 and p + 1 <= N:
            nb_list.append(int(b[p - 1]))
            na_list.append(int(b[p + 1]))
    nb = np.array(nb_list, dtype=np.float64)
    na = np.array(na_list, dtype=np.float64)
    b_even = np.array([b[n] for n in range(4, N + 1, 2)], dtype=np.float64)
    print(f"    b(p-1): mean={nb.mean():.1f}, median={np.median(nb):.1f}")
    print(f"    b(p+1): mean={na.mean():.1f}, median={np.median(na):.1f}")
    print(f"    b(even): mean={b_even.mean():.1f}, median={np.median(b_even):.1f}")
    r_before = nb.mean() / b_even.mean()
    r_after = na.mean() / b_even.mean()
    print(f"    Ratio b(p-1)/b(even) = {r_before:.4f}  "
          f"({'MORE' if r_before > 1 else 'LESS'} buildable)")
    print(f"    Ratio b(p+1)/b(even) = {r_after:.4f}  "
          f"({'MORE' if r_after > 1 else 'LESS'} buildable)")

    # --- [5] Prime power structure ---
    print(f"\n[5] Prime power buildability (p^k for small primes) ...")
    print(f"    {'p':>5}  {'p^2':>10}  {'p^3':>10}  {'p^4':>10}  {'p^5':>10}  "
          f"{'F(p^2)':>10}  {'F(p^3)':>10}  {'F(p^4)':>10}  {'F(p^5)':>10}")
    for p in primes[:30]:  # first 30 primes
        row = [f"{p:5d}"]
        for k in range(2, 6):
            pk = p ** k
            row.append(f"{pk:10d}" if pk <= N else f"{'---':>10}")
        for k in range(2, 6):
            pk = p ** k
            row.append(f"{F[pk]:10d}" if pk <= N else f"{'---':>10}")
        print(f"    {'  '.join(row)}")

    # F at prime powers for ALL primes, track the ratio F(p^2) / F(p^3) etc
    print(f"\n    Prime power F ratios (primes where p^3 <= {N:,}):")
    ratios_23, ratios_34, ratios_45 = [], [], []
    for p in primes:
        p2, p3, p4, p5 = p**2, p**3, p**4, p**5
        if p3 <= N:
            ratios_23.append(F[p3] / max(F[p2], 1))
        if p4 <= N:
            ratios_34.append(F[p4] / max(F[p3], 1))
        if p5 <= N:
            ratios_45.append(F[p5] / max(F[p4], 1))
    if ratios_23:
        r23 = np.array(ratios_23)
        print(f"    F(p^3)/F(p^2): mean={r23.mean():.3f}, std={r23.std():.3f}, "
              f"range=[{r23.min():.3f}, {r23.max():.3f}] (n={len(r23)})")
    if ratios_34:
        r34 = np.array(ratios_34)
        print(f"    F(p^4)/F(p^3): mean={r34.mean():.3f}, std={r34.std():.3f}, "
              f"range=[{r34.min():.3f}, {r34.max():.3f}] (n={len(r34)})")
    if ratios_45:
        r45 = np.array(ratios_45)
        print(f"    F(p^5)/F(p^4): mean={r45.mean():.3f}, std={r45.std():.3f}, "
              f"range=[{r45.min():.3f}, {r45.max():.3f}] (n={len(r45)})")

    # --- [6] Mod 6 breakdown ---
    print(f"\n[6] Buildability by residue class mod 6 ...")
    for r in range(6):
        start = r if r >= 2 else r + 6
        vals = [int(b[n]) for n in range(start, N + 1, 6)]
        if vals:
            arr = np.array(vals, dtype=np.float64)
            n_zero = sum(1 for v in vals if v == 0)
            print(f"    n={r} (mod 6): mean b={arr.mean():.1f}, "
                  f"zeros={n_zero:,}/{len(vals):,} ({100*n_zero/len(vals):.1f}%)")

    # --- [7] Unique factor signatures ---
    # Find composites whose factorisation involves a "rare" largest prime factor
    # relative to their size — these are the ones where only specific primes
    # can build them, the "warning signs" of nearby primes
    print(f"\n[7] Factor signature analysis ...")
    # For each composite n, compute: number of distinct prime factors (omega),
    # largest prime factor (lpf), and ratio lpf/n
    # Composites near primes: look at n = p+1 and n = p-1
    lpf_near_prime = []
    omega_near_prime = []
    lpf_all_composite = []
    omega_all_composite = []

    for n in range(4, min(N + 1, 200001)):
        if is_prime[n]:
            continue
        lp = largest_prime_factor(n, spf)
        om = omega(n, spf)
        lpf_all_composite.append(lp / n)
        omega_all_composite.append(om)
        # Is this adjacent to a prime?
        if (n > 2 and is_prime[n - 1]) or (n + 1 <= N and is_prime[n + 1]):
            lpf_near_prime.append(lp / n)
            omega_near_prime.append(om)

    if lpf_near_prime:
        lnp = np.array(lpf_near_prime)
        lac = np.array(lpf_all_composite)
        onp = np.array(omega_near_prime, dtype=np.float64)
        oac = np.array(omega_all_composite, dtype=np.float64)
        print(f"    Composites near primes (n=p+/-1): {len(lnp):,}")
        print(f"    lpf/n near primes: mean={lnp.mean():.4f}")
        print(f"    lpf/n all composites: mean={lac.mean():.4f}")
        print(f"    -> Near-prime composites have {'LARGER' if lnp.mean() > lac.mean() else 'SMALLER'} "
              f"largest prime factor (ratio {lnp.mean()/lac.mean():.3f}x)")
        print(f"    omega near primes: mean={onp.mean():.3f}")
        print(f"    omega all composites: mean={oac.mean():.3f}")
        print(f"    -> Near-prime composites have {'MORE' if onp.mean() > oac.mean() else 'FEWER'} "
              f"distinct prime factors")

    # --- [8] "Lonely" composites: low buildability relative to neighbors ---
    print(f"\n[8] Composites with anomalously low buildability ...")
    # Find composites where b(n) is much lower than b(n-2) and b(n+2)
    lonely = []
    for n in range(4, min(N + 1, 200001)):
        if is_prime[n] or n < 4 or n + 2 > N:
            continue
        if b[n] > 0 and b[n - 2] > 0 and b[n + 2] > 0:
            ratio = b[n] / max(min(b[n - 2], b[n + 2]), 1)
            if ratio < 0.05 and b[n] < 10:  # very low relative to neighbors
                factors = full_factorisation(n, spf)
                fstr = "*".join(str(f) for f in factors)
                lonely.append((n, int(b[n]), int(b[n-2]), int(b[n+2]), fstr))

    if lonely:
        print(f"    Found {len(lonely)} lonely composites (b < 5% of neighbors, b < 10)")
        for n, bn, bm2, bp2, fstr in lonely[:20]:
            print(f"    n={n:>8}  b={bn:>3}  b(n-2)={bm2:>6}  b(n+2)={bp2:>6}  = {fstr}")
    else:
        print(f"    None found in range (composites are generally well-connected)")

    # --- [9] Top 20 most buildable ---
    print(f"\n[9] Top 20 most buildable numbers ...")
    top_idx = np.argsort(b)[::-1][:20]
    for rank, idx in enumerate(top_idx, 1):
        n = int(idx)
        factors = full_factorisation(n, spf)
        fstr = " * ".join(str(f) for f in factors)
        print(f"    {rank:2d}. n={n:>8,}  b={b[n]:>12,}  = {fstr}")

    # --- [10] Growth rate ---
    print(f"\n[10] Growth rate: log F(n) vs log n for composites ...")
    composites = [n for n in range(4, min(N + 1, 100001)) if not is_prime[n]]
    if composites:
        log_n = np.log(np.array(composites, dtype=np.float64))
        log_F = np.log(np.array([F[n] for n in composites], dtype=np.float64) + 1)
        coeffs = np.polyfit(log_n, log_F, 1)
        print(f"    log F(n) ~ {coeffs[0]:.3f} * log n + {coeffs[1]:.3f}")
        print(f"    (F(n) ~ n^{coeffs[0]:.3f} on average for composites)")

    # --- [11] Buildability in prime gaps ---
    print(f"\n[11] Buildability in prime gaps ...")
    gap_max_b, gap_sizes = [], []
    for i in range(len(primes) - 1):
        p1, p2 = primes[i], primes[i + 1]
        if p2 - p1 <= 2:
            continue
        gap_vals = [int(b[n]) for n in range(p1 + 1, p2)]
        if gap_vals:
            gap_max_b.append(max(gap_vals))
            gap_sizes.append(p2 - p1)
    if gap_max_b:
        gm = np.array(gap_max_b, dtype=np.float64)
        gs = np.array(gap_sizes, dtype=np.float64)
        print(f"    Gaps: {len(gm):,}, gap size mean={gs.mean():.1f}, max={gs.max():.0f}")
        print(f"    Max b in gap: mean={gm.mean():.1f}, max={gm.max():.0f}")
        corr = np.corrcoef(gs, gm)[0, 1]
        print(f"    Correlation(gap_size, max_b): {corr:.4f}")

    # --- CSV export ---
    if csv_path:
        print(f"\n[12] Writing CSV to {csv_path} ...")
        out = Path(csv_path)
        out.parent.mkdir(parents=True, exist_ok=True)
        with open(out, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["n", "F_n", "buildability", "is_prime", "n_mod6",
                        "omega", "lpf", "spf_n"])
            for n in range(2, N + 1):
                ip = int(is_prime[n])
                om = omega(n, spf) if not ip else 1
                lp = largest_prime_factor(n, spf) if not ip else n
                w.writerow([n, int(F[n]), int(b[n]), ip, n % 6, om, lp, int(spf[n])])
        print(f"    done ({out.stat().st_size / 1024 / 1024:.1f} MB)")

    print(f"\n[total: {time.time() - t0:.1f}s]")
    print("done.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Buildability landscape")
    parser.add_argument("--limit", type=int, default=100_000,
                        help="Compute F(n) for n up to this limit")
    parser.add_argument("--csv", type=str, default=None,
                        help="Optional CSV output path")
    args = parser.parse_args()
    analyze(args.limit, args.csv)
