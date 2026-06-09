"""Cross-correlation of buildability and Goldbach residuals.

The "puzzle piece edge" test: do the noise patterns in multiplicative
buildability (F(n)) and additive Goldbach representations (r(n)) share
structure after removing their smooth trends?

Also: exponent signature catalogue — map every factorisation shape
to its buildability, showing how dragon-curve fold geometry determines F.

Usage:
    py -3 goldeen/residual_cross.py --limit 500000
    py -3 goldeen/residual_cross.py --limit 1000000 --save-plots

Author: Keel Tremor
"""
from __future__ import annotations

import argparse
import sys
import time
from collections import Counter
from pathlib import Path

try:
    sys.stdout.reconfigure(encoding="utf-8")
except Exception:
    pass

import numpy as np

SCRIPT_DIR = Path(__file__).parent
sys.path.insert(0, str(SCRIPT_DIR))
from buildability import ordered_factorisations, smallest_prime_factor  # noqa: E402
from comet import goldbach_r_fft, hardy_littlewood, sieve, sieve_mask  # noqa: E402


def exponent_signature(n: int, spf: np.ndarray) -> tuple[int, ...]:
    """Sorted exponent vector (descending) of n's prime factorisation."""
    if n <= 1:
        return ()
    exponents: dict[int, int] = {}
    while n > 1:
        p = int(spf[n])
        exponents[p] = exponents.get(p, 0) + 1
        n //= p
    return tuple(sorted(exponents.values(), reverse=True))


def smooth_trend(x: np.ndarray, window: int = 1001) -> np.ndarray:
    """Simple moving average to extract smooth trend."""
    kernel = np.ones(window) / window
    # Pad to handle edges
    padded = np.pad(x, (window // 2, window // 2), mode='edge')
    smoothed = np.convolve(padded, kernel, mode='valid')
    return smoothed[:len(x)]


def main(N: int, save_plots: bool = False):
    t0 = time.time()
    print(f"=== Residual cross-correlation + exponent signatures, N={N:,} ===\n")

    # --- Part 1: Exponent signature catalogue ---
    print("[1] Building exponent signature catalogue ...")
    t1 = time.time()
    F = ordered_factorisations(N)
    spf = smallest_prime_factor(N)
    is_prime = sieve_mask(N)

    # Map each n to its exponent signature, collect F values by signature
    sig_to_F: dict[tuple[int, ...], list[int]] = {}
    sig_counts: Counter[tuple[int, ...]] = Counter()

    for n in range(2, N + 1):
        sig = exponent_signature(n, spf)
        sig_counts[sig] += 1
        if sig not in sig_to_F:
            sig_to_F[sig] = []
        if len(sig_to_F[sig]) < 5:  # just keep a few examples
            sig_to_F[sig].append((n, int(F[n])))

    print(f"    done in {time.time() - t1:.1f}s")
    print(f"    Unique exponent signatures: {len(sig_counts):,}")

    # Verify: F is constant within each signature
    print(f"\n    Exponent signature -> F(n) mapping (dragon curve fold catalogue):")
    print(f"    {'Signature':>20}  {'F':>8}  {'Count':>8}  {'Omega':>5}  {'Examples'}")
    print(f"    {'-'*80}")

    # Sort by Omega (total exponent sum), then by signature
    sorted_sigs = sorted(sig_counts.keys(),
                         key=lambda s: (sum(s), s))

    for sig in sorted_sigs[:40]:  # first 40 signatures
        examples = sig_to_F[sig]
        F_vals = set(f for _, f in examples)
        F_val = examples[0][1]
        omega_total = sum(sig)
        consistent = "YES" if len(F_vals) == 1 else f"NO: {F_vals}"
        ex_str = ", ".join(f"{n}" for n, _ in examples[:3])
        print(f"    {str(sig):>20}  {F_val:>8}  {sig_counts[sig]:>8}  "
              f"{omega_total:>5}  {ex_str}  [{consistent}]")

    # Check if F is truly constant within signatures
    print(f"\n[2] Verifying F is constant within each exponent signature ...")
    # Need to check more than 5 examples for large signatures
    violations = 0
    for n in range(2, min(N + 1, 200001)):
        sig = exponent_signature(n, spf)
        expected_F = sig_to_F[sig][0][1]
        if int(F[n]) != expected_F:
            violations += 1
            if violations <= 5:
                print(f"    VIOLATION: n={n}, sig={sig}, F={F[n]}, expected={expected_F}")
    if violations == 0:
        print(f"    CONFIRMED: F(n) depends only on exponent signature for all n <= {min(N, 200000):,}")
        print(f"    -> Buildability is a function of SHAPE, not of which primes fill the shape")
    else:
        print(f"    {violations} violations found!")

    # --- Part 2: Cross-correlation of residuals ---
    # Only do this for even n (where r(n) is defined for Goldbach)
    print(f"\n[3] Computing Goldbach r(n) ...")
    t2 = time.time()
    r_full = goldbach_r_fft(N)
    primes_small = sieve(1000)
    hl_full = np.array([hardy_littlewood(n, primes_small) for n in range(N + 1)])
    print(f"    done in {time.time() - t2:.1f}s")

    # Goldbach residual: (r - HL) / HL for even n >= 4
    even_idx = np.arange(4, N + 1, 2)
    r_even = np.array([r_full[n] for n in even_idx], dtype=np.float64)
    hl_even = np.array([hl_full[n] for n in even_idx], dtype=np.float64)
    # Avoid division by zero
    hl_even[hl_even == 0] = 1.0
    goldbach_residual = (r_even - hl_even) / hl_even

    # Buildability residual for even n: F(n) minus smooth trend
    F_even = np.array([F[n] for n in even_idx], dtype=np.float64)
    F_trend = smooth_trend(np.log1p(F_even), window=501)
    build_residual = np.log1p(F_even) - F_trend

    print(f"\n[4] Cross-correlation of residuals (even n only) ...")
    print(f"    Series length: {len(goldbach_residual):,}")

    # Pearson correlation
    # Remove any NaN/inf
    mask = np.isfinite(goldbach_residual) & np.isfinite(build_residual)
    g_clean = goldbach_residual[mask]
    b_clean = build_residual[mask]

    corr = np.corrcoef(g_clean, b_clean)[0, 1]
    print(f"    Pearson correlation (Goldbach resid vs buildability resid): {corr:.6f}")

    # Rank correlation (Spearman) — more robust to outliers
    from scipy.stats import spearmanr, kendalltau
    spear, spear_p = spearmanr(g_clean, b_clean)
    print(f"    Spearman rank correlation: {spear:.6f}  (p={spear_p:.2e})")

    # Cross-correlation at lags
    print(f"\n[5] Lag cross-correlation (lags -20 to +20) ...")
    g_norm = (g_clean - g_clean.mean()) / (g_clean.std() + 1e-30)
    b_norm = (b_clean - b_clean.mean()) / (b_clean.std() + 1e-30)
    n_pts = len(g_norm)
    print(f"    {'Lag':>5}  {'Cross-corr':>12}")
    for lag in range(-20, 21, 2):
        if lag >= 0:
            cc = np.mean(g_norm[lag:] * b_norm[:n_pts - lag]) if lag < n_pts else 0
        else:
            cc = np.mean(g_norm[:n_pts + lag] * b_norm[-lag:]) if -lag < n_pts else 0
        marker = " <---" if abs(lag) == 0 else ""
        print(f"    {lag:>5}  {cc:>12.6f}{marker}")

    # --- Part 3: Buildability by mod classes and signature ---
    print(f"\n[6] Exponent signature frequency by Omega ...")
    omega_counts: dict[int, int] = {}
    for sig, count in sig_counts.items():
        om = sum(sig)
        omega_counts[om] = omega_counts.get(om, 0) + count
    for om in sorted(omega_counts.keys()):
        n_sigs = sum(1 for s in sig_counts if sum(s) == om)
        print(f"    Omega={om:>2}: {omega_counts[om]:>8,} numbers, "
              f"{n_sigs:>4} distinct signatures")

    # --- Part 4: Dragon curve fold depth ---
    # For each n, the "fold depth" in the p-adic dragon curve for prime p
    # is the p-adic valuation v_p(n). Track how fold depth correlates with
    # buildability deficit near primes.
    print(f"\n[7] 2-adic dragon curve: fold depth vs buildability ...")
    # v2(n) = 2-adic valuation
    def v2(n):
        if n == 0:
            return 0
        v = 0
        while n % 2 == 0:
            v += 1
            n //= 2
        return v

    # For even n, group by v2(n) and compute mean buildability
    v2_groups: dict[int, list[int]] = {}
    for n in range(4, min(N + 1, 200001), 2):
        v = v2(n)
        if v not in v2_groups:
            v2_groups[v] = []
        v2_groups[v].append(int(F[n]))

    print(f"    {'v_2(n)':>6}  {'Count':>8}  {'Mean F':>12}  {'Median F':>10}  "
          f"{'Dragon fold':>12}")
    for v in sorted(v2_groups.keys()):
        arr = np.array(v2_groups[v], dtype=np.float64)
        print(f"    {v:>6}  {len(arr):>8}  {arr.mean():>12.1f}  "
              f"{np.median(arr):>10.0f}  {'='*min(v*2, 40)}")

    # --- Part 5: Near-prime buildability gradient ---
    print(f"\n[8] Buildability gradient approaching primes ...")
    primes = [p for p in range(5, min(N + 1, 100001)) if is_prime[p]]
    # For each prime p, look at b(p-2k) for k=1,2,...,5 (even steps back)
    gradients = {d: [] for d in range(2, 12, 2)}
    for p in primes:
        for d in range(2, 12, 2):
            n = p - d
            if n >= 2 and not is_prime[n]:
                gradients[d].append(int(F[n]))

    print(f"    Distance from prime -> mean F (how buildability drops approaching a prime):")
    for d in sorted(gradients.keys()):
        arr = np.array(gradients[d], dtype=np.float64)
        print(f"    p-{d:>2}: mean F = {arr.mean():>10.1f}, "
              f"median = {np.median(arr):>8.0f}")

    # Compare to random even numbers at same scale
    all_even_F = np.array([F[n] for n in range(4, min(N + 1, 100001), 2)],
                          dtype=np.float64)
    print(f"    (baseline even: mean F = {all_even_F.mean():.1f}, "
          f"median = {np.median(all_even_F):.0f})")

    if save_plots:
        try:
            import matplotlib
            matplotlib.use('Agg')
            import matplotlib.pyplot as plt

            out_dir = SCRIPT_DIR / "out" / "buildability"
            out_dir.mkdir(parents=True, exist_ok=True)

            # Plot 1: scatter of buildability vs Goldbach residual
            fig, ax = plt.subplots(figsize=(10, 6))
            sample = np.random.default_rng(42).choice(len(g_clean),
                                                       size=min(20000, len(g_clean)),
                                                       replace=False)
            ax.scatter(g_clean[sample], b_clean[sample], s=1, alpha=0.3)
            ax.set_xlabel("Goldbach residual (r-HL)/HL")
            ax.set_ylabel("Buildability residual (log F - trend)")
            ax.set_title(f"Cross-correlation: r={corr:.4f}, N={N:,}")
            path1 = out_dir / f"cross_scatter_{N}.png"
            fig.savefig(path1, dpi=110)
            plt.close(fig)
            print(f"\n    Saved: {path1}")

            # Plot 2: exponent signature F values
            fig, ax = plt.subplots(figsize=(12, 6))
            sigs_sorted = sorted(sig_to_F.keys(), key=lambda s: (sum(s), s))
            x_labels = []
            y_vals = []
            for sig in sigs_sorted[:60]:
                x_labels.append(str(sig))
                y_vals.append(sig_to_F[sig][0][1])
            ax.bar(range(len(y_vals)), np.log2(np.array(y_vals, dtype=float) + 1))
            ax.set_xticks(range(len(x_labels)))
            ax.set_xticklabels(x_labels, rotation=90, fontsize=6)
            ax.set_ylabel("log2(F)")
            ax.set_title("Buildability by exponent signature (dragon curve fold catalogue)")
            fig.tight_layout()
            path2 = out_dir / f"signature_catalogue_{N}.png"
            fig.savefig(path2, dpi=110)
            plt.close(fig)
            print(f"    Saved: {path2}")

        except ImportError:
            print("\n    matplotlib not available, skipping plots")

    print(f"\n[total: {time.time() - t0:.1f}s]")
    print("done.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Residual cross-correlation + exponent signatures")
    parser.add_argument("--limit", type=int, default=500_000)
    parser.add_argument("--save-plots", action="store_true")
    args = parser.parse_args()
    main(args.limit, args.save_plots)
