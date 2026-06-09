"""GUE / pair-correlation comparison for Goldbach residuals.

Montgomery-Odlyzko: normalized spacings between Riemann zeta zeros follow the
GUE (Gaussian Unitary Ensemble) pair correlation 1 - (sin(pi*x)/(pi*x))^2, and
their nearest-neighbor distribution follows (approximately) the Wigner surmise
p(s) = (32/pi^2) s^2 exp(-4 s^2 / pi). This is one of the deepest empirical
findings in number theory — it ties RH to random matrix theory.

Question: do the positions of Goldbach "dips" (even n where r(n) is unusually
small relative to its Hardy-Littlewood trend) exhibit the same GUE statistics,
or do they behave as a Poisson process (independent random points)?

If GUE: Goldbach and RH are empirically entangled — major.
If Poisson: Goldbach dips are i.i.d. random — confirms the white-noise decomposition.

We compare:
  (a) empirical nearest-neighbor spacing distribution of Goldbach dips
  (b) empirical pair correlation function
against the GUE Wigner surmise and Poisson nulls, and (if mpmath is available)
against actual zeta zero spacings computed on the fly.
"""
from __future__ import annotations
import math
import sys
from pathlib import Path

try:
    sys.stdout.reconfigure(encoding="utf-8")
except Exception:
    pass

from comet import goldbach_r, hardy_littlewood, sieve


PI = math.pi


def wigner_gue(s):
    """Wigner surmise for GUE: good approximation to true GUE NN spacing distribution."""
    import numpy as np
    return (32 / PI**2) * s**2 * np.exp(-4 * s**2 / PI)


def poisson_nn(s):
    import numpy as np
    return np.exp(-s)


def gue_pair_correlation(x):
    """R2(x) = 1 - (sin(pi x)/(pi x))^2  — the GUE pair correlation function."""
    import numpy as np
    out = np.ones_like(x, dtype=np.float64)
    nz = x != 0
    out[nz] = 1 - (np.sin(PI * x[nz]) / (PI * x[nz])) ** 2
    return out


def compute_dips(N: int, threshold_pct: float = 5.0):
    """Return positions of Goldbach 'dips' — even n in the bottom threshold_pct of
    the detrended residual (r(n) - HL(n))/sqrt(HL(n)).
    """
    import numpy as np
    r_arr = goldbach_r(N)
    primes_small = sieve(int(N**0.5) + 1)
    evens = np.arange(4, N + 1, 2)
    r_vals = np.array([int(r_arr[int(n)]) for n in evens], dtype=np.float64)
    hl_vals = np.array([hardy_littlewood(int(n), primes_small) for n in evens], dtype=np.float64)
    # Pearson-style residual, stabilizes variance
    residual = (r_vals - hl_vals) / np.sqrt(hl_vals + 1e-9)
    # threshold at lower percentile
    cut = np.percentile(residual, threshold_pct)
    dip_mask = residual < cut
    dip_positions = evens[dip_mask]
    print(f"found {len(dip_positions)} dips (bottom {threshold_pct}% of residual)")
    print(f"  residual cutoff: {cut:.4f}  (mean={residual.mean():.4f} std={residual.std():.4f})")
    return dip_positions, residual, evens


def compute_dips_comb_detrended(N: int, threshold_pct: float = 5.0, mod: int = 30):
    """Same as compute_dips but first subtract class-mean of Pearson residual per n mod `mod`.

    Use after spectra_comb_subtract-style detrending so dip spacings are less mod-lattice dominated.
    """
    import numpy as np

    r_arr = goldbach_r(N)
    primes_small = sieve(int(N**0.5) + 1)
    evens = np.arange(4, N + 1, 2)
    r_vals = np.array([int(r_arr[int(n)]) for n in evens], dtype=np.float64)
    hl_vals = np.array([hardy_littlewood(int(n), primes_small) for n in evens], dtype=np.float64)
    residual = (r_vals - hl_vals) / np.sqrt(hl_vals + 1e-9)
    means = {}
    for n, rv in zip(evens, residual):
        k = int(n) % mod
        means.setdefault(k, []).append(rv)
    for k in list(means):
        means[k] = float(np.mean(means[k]))
    res2 = np.array([rv - means[int(n) % mod] for n, rv in zip(evens, residual)], dtype=np.float64)
    cut = np.percentile(res2, threshold_pct)
    dip_mask = res2 < cut
    dip_positions = evens[dip_mask]
    print(
        f"found {len(dip_positions)} dips (comb-detrend mod {mod}, bottom {threshold_pct}% of residual)"
    )
    print(f"  residual cutoff: {cut:.4f}  (mean={res2.mean():.4f} std={res2.std():.4f})")
    return dip_positions, res2, evens


def nearest_neighbor_spacings(positions):
    import numpy as np
    pos = np.asarray(positions, dtype=np.float64)
    diffs = np.diff(pos)
    # normalize to mean 1
    return diffs / diffs.mean(), diffs.mean()


def local_minima_positions(evens, y, min_sep: int = 1):
    """Strict local minima of y on the even grid (interior points only)."""
    import numpy as np

    evens = np.asarray(evens, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    n = len(y)
    if n < 3:
        return np.array([], dtype=np.float64)
    mask = np.zeros(n, dtype=bool)
    for i in range(1, n - 1):
        if y[i] < y[i - 1] and y[i] < y[i + 1]:
            mask[i] = True
    pos = evens[mask]
    if min_sep > 1 and len(pos) > 1:
        # thin: keep every k-th minimum in order (cheap decimation)
        pos = pos[::min_sep]
    return pos


def pair_correlation(positions, bins=60, max_x=5.0):
    """Empirical pair correlation function: normalized histogram of pairwise
    distances within a window, scaled so a Poisson process gives R2 = 1."""
    import numpy as np
    pos = np.asarray(positions, dtype=np.float64)
    # unfold to mean-1 spacing
    diffs = np.diff(pos)
    mean_spacing = diffs.mean()
    unfolded = pos / mean_spacing
    # all pairwise differences in a sliding window for efficiency
    hist = np.zeros(bins, dtype=np.float64)
    edges = np.linspace(0, max_x, bins + 1)
    widths = edges[1] - edges[0]
    # Use sliding: for each i, consider j in [i+1, i+window_size]
    window_size = 200
    n_total = 0
    for i in range(len(unfolded) - 1):
        j_end = min(i + 1 + window_size, len(unfolded))
        deltas = unfolded[i + 1 : j_end] - unfolded[i]
        deltas = deltas[deltas < max_x]
        if len(deltas):
            h, _ = np.histogram(deltas, bins=edges)
            hist += h
            n_total += (j_end - i - 1)
    # For Poisson, expected count per bin = (bin_width) * n_total
    if n_total == 0:
        return edges, hist
    expected_poisson = widths * n_total
    R2 = hist / expected_poisson
    return edges, R2


def fetch_zeta_zero_spacings(n_zeros: int = 1000):
    """Try to get actual zeta zero normalized spacings. Returns None if mpmath unavailable."""
    try:
        import mpmath
    except ImportError:
        print("mpmath not installed — skipping actual zeta zeros (Wigner surmise will stand in).")
        return None
    print(f"computing first {n_zeros} Riemann zeta zeros (this may take a bit)...")
    zeros = []
    for k in range(1, n_zeros + 1):
        z = mpmath.zetazero(k)
        zeros.append(float(z.imag))
        if k % 100 == 0:
            print(f"  computed {k} zeros", flush=True)
    import numpy as np
    zeros = np.array(zeros)
    diffs = np.diff(zeros)
    # Riemann-von Mangoldt normalization: local mean spacing ~ 2*pi / log(t/(2*pi))
    local_means = 2 * PI / np.log(zeros[:-1] / (2 * PI))
    normalized = diffs / local_means
    return normalized


def main(N: int = 1_000_000, threshold_pct: float = 5.0, zeta_zeros: int = 500) -> None:
    import numpy as np

    print(f"=== GUE vs Poisson test for Goldbach dips, N={N} ===\n")
    dip_positions, residual, evens = compute_dips(N, threshold_pct)

    # Goldbach nearest-neighbor spacings
    gb_nn, gb_mean_spacing = nearest_neighbor_spacings(dip_positions)
    print(f"\nmean raw spacing between dips: {gb_mean_spacing:.2f}")
    print(f"NN spacing stats (normalized): mean={gb_nn.mean():.4f} std={gb_nn.std():.4f}")

    # Compare to Poisson: expected mean=1, std=1
    # Compare to GUE (Wigner): expected mean=1, std approx 0.5227
    print(f"  Poisson null:  mean=1.0  std=1.0")
    print(f"  GUE   null:    mean=1.0  std~0.5227")

    # KS test
    from scipy import stats as spstats
    # Poisson CDF: 1 - exp(-s)
    poisson_cdf = lambda s: 1 - np.exp(-np.maximum(s, 0))
    # Wigner GUE CDF (approximation — numerical integration of the surmise)
    s_grid = np.linspace(0, 10, 10001)
    pdf_gue = wigner_gue(s_grid)
    cdf_gue_grid = np.cumsum(pdf_gue) * (s_grid[1] - s_grid[0])
    cdf_gue_grid /= cdf_gue_grid[-1]
    def cdf_gue(s):
        return np.interp(np.maximum(s, 0), s_grid, cdf_gue_grid)

    ks_poisson = spstats.kstest(gb_nn, poisson_cdf)
    ks_gue = spstats.kstest(gb_nn, cdf_gue)
    print(f"\nKS test vs Poisson: stat={ks_poisson.statistic:.4f}  p={ks_poisson.pvalue:.2e}")
    print(f"KS test vs GUE:     stat={ks_gue.statistic:.4f}  p={ks_gue.pvalue:.2e}")
    if ks_gue.statistic < ks_poisson.statistic:
        print(">> closer to GUE")
    else:
        print(">> closer to Poisson")

    # pair correlation
    edges, R2 = pair_correlation(dip_positions)
    centers = (edges[:-1] + edges[1:]) / 2

    # Optional: actual zeta zero spacings
    zeta_normalized = fetch_zeta_zero_spacings(zeta_zeros)

    # --- plots ---
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        return

    fig, axes = plt.subplots(2, 2, figsize=(13, 10))

    ax = axes[0, 0]
    bins = np.linspace(0, 4, 60)
    ax.hist(gb_nn, bins=bins, density=True, alpha=0.55, label="Goldbach dips", color="C0")
    xs = np.linspace(0.01, 4, 400)
    ax.plot(xs, wigner_gue(xs), "r-", lw=1.4, label="GUE (Wigner surmise)")
    ax.plot(xs, poisson_nn(xs), "g--", lw=1.2, label="Poisson")
    ax.set_xlabel("normalized spacing s")
    ax.set_ylabel("p(s)")
    ax.set_title(f"NN spacing distribution — Goldbach dips (N={N}, bottom {threshold_pct}%)")
    ax.legend()

    if zeta_normalized is not None:
        ax = axes[0, 1]
        ax.hist(zeta_normalized, bins=bins, density=True, alpha=0.55, label="zeta zeros", color="C3")
        ax.plot(xs, wigner_gue(xs), "r-", lw=1.4, label="GUE (Wigner surmise)")
        ax.plot(xs, poisson_nn(xs), "g--", lw=1.2, label="Poisson")
        ax.set_xlabel("normalized spacing s")
        ax.set_title(f"NN spacing — first {zeta_zeros} Riemann zeros (anchor)")
        ax.legend()
    else:
        axes[0, 1].text(0.5, 0.5, "mpmath not installed\n(zeta anchor skipped)",
                        ha="center", va="center", transform=axes[0, 1].transAxes)

    ax = axes[1, 0]
    ax.plot(centers, R2, "o-", ms=3, label="Goldbach R2(x) empirical")
    ax.axhline(1.0, color="green", lw=0.8, ls="--", label="Poisson")
    xg = np.linspace(0.01, 5, 500)
    ax.plot(xg, gue_pair_correlation(xg), "r-", lw=1.2, label="GUE  1 - (sin pi x / pi x)^2")
    ax.set_xlabel("normalized distance x")
    ax.set_ylabel("R2(x)")
    ax.set_title("Pair correlation — Goldbach dips")
    ax.set_xlim(0, 5)
    ax.set_ylim(0, 2)
    ax.legend()

    ax = axes[1, 1]
    # Cumulative distribution comparison
    gb_sorted = np.sort(gb_nn)
    cdf_gb = np.arange(1, len(gb_sorted) + 1) / len(gb_sorted)
    ax.plot(gb_sorted, cdf_gb, label="Goldbach empirical", lw=1.2)
    ax.plot(s_grid, cdf_gue_grid, "r-", label="GUE CDF", lw=1.0)
    ax.plot(s_grid, 1 - np.exp(-s_grid), "g--", label="Poisson CDF", lw=1.0)
    ax.set_xlim(0, 4)
    ax.set_xlabel("s")
    ax.set_ylabel("CDF")
    ax.set_title("CDF comparison")
    ax.legend()

    fig.tight_layout()
    out = Path(__file__).parent / f"gue_{N}.png"
    fig.savefig(out, dpi=120)
    print(f"\nwrote {out}")


def main_comb_residual_minima(N: int, mod: int) -> None:
    """GUE-style NN spacing of local minima of comb-detrended (r-HL)/HL (not dip percentile)."""
    import numpy as np
    from scipy import stats as spstats

    print(f"=== GUE test on LOCAL MINIMA of comb-detrended residual (mod {mod}), N={N} ===\n")
    r_arr = goldbach_r(N)
    primes_small = sieve(int(N**0.5) + 1)
    evens = np.arange(4, N + 1, 2)
    r_vals = np.array([int(r_arr[int(n)]) for n in evens], dtype=np.float64)
    hl_vals = np.array([hardy_littlewood(int(n), primes_small) for n in evens], dtype=np.float64)
    residual_rel = (r_vals - hl_vals) / np.maximum(hl_vals, 1e-12)
    residual_rel = residual_rel[10:]
    ev_trim = evens[10:]
    means = {}
    for n, rv in zip(ev_trim, residual_rel):
        k = int(n) % mod
        means.setdefault(k, []).append(rv)
    for k in list(means):
        means[k] = float(np.mean(means[k]))
    detrend = np.array(
        [rv - means[int(n) % mod] for n, rv in zip(ev_trim, residual_rel)], dtype=np.float64
    )
    pos = local_minima_positions(ev_trim, detrend, min_sep=1)
    print(f"local minima count: {len(pos)}")
    if len(pos) < 5:
        print("too few minima; increase N")
        return
    gb_nn, mean_sp = nearest_neighbor_spacings(pos)
    print(f"mean raw spacing between minima: {mean_sp:.2f}")
    print(f"NN normalized: mean={gb_nn.mean():.4f} std={gb_nn.std():.4f}")

    s_grid = np.linspace(0, 10, 10001)
    pdf_gue = wigner_gue(s_grid)
    cdf_gue_grid = np.cumsum(pdf_gue) * (s_grid[1] - s_grid[0])
    cdf_gue_grid /= cdf_gue_grid[-1]

    def cdf_gue(s):
        return np.interp(np.maximum(s, 0), s_grid, cdf_gue_grid)

    poisson_cdf = lambda s: 1 - np.exp(-np.maximum(s, 0))
    ks_poisson = spstats.kstest(gb_nn, poisson_cdf)
    ks_gue = spstats.kstest(gb_nn, cdf_gue)
    print(f"\nKS vs Poisson: stat={ks_poisson.statistic:.4f}  p={ks_poisson.pvalue:.2e}")
    print(f"KS vs GUE:     stat={ks_gue.statistic:.4f}  p={ks_gue.pvalue:.2e}")

    try:
        import matplotlib.pyplot as plt
    except ImportError:
        return
    fig, ax = plt.subplots(1, 1, figsize=(8, 5))
    bins = np.linspace(0, 4, 50)
    ax.hist(gb_nn, bins=bins, density=True, alpha=0.55, label="minima spacings")
    xs = np.linspace(0.01, 4, 400)
    ax.plot(xs, wigner_gue(xs), "r-", lw=1.2, label="GUE")
    ax.plot(xs, poisson_nn(xs), "g--", lw=1.0, label="Poisson")
    ax.set_title(f"NN spacings — local minima after mod-{mod} comb detrend")
    ax.legend()
    out = Path(__file__).parent / f"gue_residual_minima_{N}_M{mod}.png"
    fig.tight_layout()
    fig.savefig(out, dpi=120)
    print(f"wrote {out}")


def main_detrended(N: int, threshold_pct: float, zeta_zeros: int, mod: int) -> None:
    """GUE-style analysis on comb-detrended dips (see compute_dips_comb_detrended)."""
    import numpy as np
    from scipy import stats as spstats

    print(f"=== GUE test on COMB-DETRENDED dips (mod {mod}), N={N} ===\n")
    dip_positions, _, _ = compute_dips_comb_detrended(N, threshold_pct, mod)
    if len(dip_positions) < 5:
        print("too few dips; increase N or threshold")
        return
    gb_nn, gb_mean_spacing = nearest_neighbor_spacings(dip_positions)
    print(f"mean raw spacing: {gb_mean_spacing:.2f}")
    print(f"NN spacing stats: mean={gb_nn.mean():.4f} std={gb_nn.std():.4f}")

    s_grid = np.linspace(0, 10, 10001)
    pdf_gue = wigner_gue(s_grid)
    cdf_gue_grid = np.cumsum(pdf_gue) * (s_grid[1] - s_grid[0])
    cdf_gue_grid /= cdf_gue_grid[-1]

    def cdf_gue(s):
        return np.interp(np.maximum(s, 0), s_grid, cdf_gue_grid)

    poisson_cdf = lambda s: 1 - np.exp(-np.maximum(s, 0))
    ks_poisson = spstats.kstest(gb_nn, poisson_cdf)
    ks_gue = spstats.kstest(gb_nn, cdf_gue)
    print(f"\nKS vs Poisson: stat={ks_poisson.statistic:.4f}  p={ks_poisson.pvalue:.2e}")
    print(f"KS vs GUE:     stat={ks_gue.statistic:.4f}  p={ks_gue.pvalue:.2e}")

    try:
        import matplotlib.pyplot as plt
    except ImportError:
        return
    fig, ax = plt.subplots(1, 1, figsize=(8, 5))
    bins = np.linspace(0, 4, 50)
    ax.hist(gb_nn, bins=bins, density=True, alpha=0.55, label="comb-detrended dips")
    xs = np.linspace(0.01, 4, 400)
    ax.plot(xs, wigner_gue(xs), "r-", lw=1.2, label="GUE")
    ax.plot(xs, poisson_nn(xs), "g--", lw=1.0, label="Poisson")
    ax.set_title(f"NN spacings — comb-detrend mod {mod}")
    ax.legend()
    out = Path(__file__).parent / f"gue_combdetrend_{N}_M{mod}.png"
    fig.tight_layout()
    fig.savefig(out, dpi=120)
    print(f"wrote {out}")


if __name__ == "__main__":
    if "--residual-minima" in sys.argv:
        sys.argv = [a for a in sys.argv if a != "--residual-minima"]
        N = int(sys.argv[1]) if len(sys.argv) > 1 else 500_000
        mod = int(sys.argv[2]) if len(sys.argv) > 2 else 30
        main_comb_residual_minima(N, mod)
    elif "--comb-detrend" in sys.argv:
        sys.argv = [a for a in sys.argv if a != "--comb-detrend"]
        N = int(sys.argv[1]) if len(sys.argv) > 1 else 500_000
        threshold = float(sys.argv[2]) if len(sys.argv) > 2 else 5.0
        zz = int(sys.argv[3]) if len(sys.argv) > 3 else 300
        mod = int(sys.argv[4]) if len(sys.argv) > 4 else 30
        main_detrended(N, threshold, zz, mod)
    else:
        N = int(sys.argv[1]) if len(sys.argv) > 1 else 1_000_000
        threshold = float(sys.argv[2]) if len(sys.argv) > 2 else 5.0
        zz = int(sys.argv[3]) if len(sys.argv) > 3 else 500
        main(N, threshold, zz)
