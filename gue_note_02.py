"""Goldeen Note 02: FFT-notched Goldbach residual spacing statistics.

Follow-up to Note 01 (gue_note_01.py). Note 01 used per-class-mean comb
subtraction at M in {30, 210, 2310} as the "cleaning" step before running
nearest-neighbor spacing statistics on local minima of the Pearson residual.
The result was that the cleaning was insufficient: per-class means only remove
constant offsets per residue class, leaving the mod-6 alternating pattern
intact, which produced a discrete lattice histogram at {4, 6, 8, 10} in raw
spacing — indistinguishable from phase-randomized surrogates at KS ~ 0.49
(Poisson) and ~0.27 (GUE). The lattice lock was measured, not randomness.

Note 02 replaces the cleaning step with explicit FFT-domain notching:

1. Compute Pearson residual ε(n) = (r(n) - HL(n)) / sqrt(HL(n)), same as Note 01.
2. FFT of ε.
3. Identify the largest power spectrum peaks (top N_peaks, typically ~50)
   and zero out their Fourier bins plus a small window on each side.
4. Inverse FFT to recover ε_notched — a signal with the arithmetic comb
   surgically removed.
5. Run the same spacing pipeline on ε_notched: strict local minima, NN
   spacings normalized to mean 1, KS vs Poisson and GUE, phase-randomized
   surrogates, block-bootstrap CIs.
6. ζ-zero anchor via mpmath.
7. Figures + JSON + markdown note.

Author: Keel Tremor
"""
from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

try:
    sys.stdout.reconfigure(encoding="utf-8")
except Exception:
    pass

import numpy as np
from scipy import stats as spstats

SCRIPT_DIR = Path(__file__).parent
sys.path.insert(0, str(SCRIPT_DIR))
from comet import goldbach_r, hardy_littlewood, sieve  # noqa: E402


# Locked defaults — matched to Note 01 for comparability where sensible,
# slightly reduced on surrogate and bootstrap counts to keep runtime ~15-20 min.
DEFAULT_N = 10_000_000
DEFAULT_SEED = 42
DEFAULT_N_SURROGATES = 50
DEFAULT_N_BOOTSTRAP = 200
DEFAULT_ZETA_ZEROS = 300
DEFAULT_N_NOTCH_PEAKS = 120
DEFAULT_NOTCH_WINDOW = 3
DEFAULT_BLOCK_LENGTH = 20
DEFAULT_LOW_FREQ_CUTOFF_BINS = 200  # zero out drift / very-low-frequency bins before peak search


def compute_pearson_residual(N: int):
    """Compute epsilon(n) = (r(n) - HL(n)) / sqrt(max(HL(n), 1e-9)).

    Returns (eps, evens) as float64 numpy arrays.
    """
    print(f"Computing r(n) via FFT for N={N:,}...")
    t0 = time.time()
    r_arr = goldbach_r(N)
    print(f"  goldbach_r: {time.time() - t0:.2f}s")

    primes_small = sieve(int(N ** 0.5) + 1)
    evens = np.arange(4, N + 1, 2)
    r_vals = np.array([int(r_arr[int(n)]) for n in evens], dtype=np.float64)

    print("  computing HL(n) per even n (this is usually the slow step)...")
    t1 = time.time()
    hl_vals = np.empty(len(evens), dtype=np.float64)
    for i, n in enumerate(evens):
        hl_vals[i] = hardy_littlewood(int(n), primes_small)
    print(f"  HL: {time.time() - t1:.2f}s")

    eps0 = 1e-9
    eps_vals = (r_vals - hl_vals) / np.sqrt(np.maximum(hl_vals, eps0))
    return eps_vals, evens


def fft_notch_top_peaks(
    eps_signal: np.ndarray,
    n_peaks: int,
    window: int,
    low_freq_cutoff_bins: int = DEFAULT_LOW_FREQ_CUTOFF_BINS,
):
    """Zero out the top-N power spectrum peaks of eps_signal.

    Before selecting peaks, zeros DC and the low-frequency bins [0, cutoff]
    to prevent slow-drift components from soaking up the notch budget. This
    acts as a soft high-pass filter — all "drift-level" frequencies are
    removed unconditionally, then the greedy top-peak notching operates only
    on the remaining higher-frequency range.

    Returns (cleaned_signal, peaks) where peaks is a list of (bin_idx, freq)
    tuples for the notched peaks in order of selection.
    """
    N = len(eps_signal)
    fft = np.fft.rfft(eps_signal)
    fft_notched = fft.copy()

    # Zero DC + low-frequency drift band unconditionally
    cutoff = max(0, min(low_freq_cutoff_bins, len(fft_notched) - 1))
    fft_notched[: cutoff + 1] = 0.0

    mag = np.abs(fft_notched)
    mag[: cutoff + 1] = 0.0

    n_bins = len(fft_notched)
    peaks_removed = []
    for _ in range(n_peaks):
        peak_idx = int(np.argmax(mag))
        if mag[peak_idx] <= 0:
            break
        peak_freq = peak_idx / N
        peaks_removed.append((peak_idx, peak_freq))
        for offset in range(-window, window + 1):
            idx = peak_idx + offset
            if 0 <= idx < n_bins:
                fft_notched[idx] = 0.0
                mag[idx] = 0.0

    cleaned = np.fft.irfft(fft_notched, n=N)
    return cleaned.astype(np.float64), peaks_removed


def strict_local_minima_indices(signal: np.ndarray) -> np.ndarray:
    """Return indices i where signal[i] < signal[i-1] and signal[i] < signal[i+1].

    Operates on interior points only. Uses strict inequality — no tolerance.
    """
    if len(signal) < 3:
        return np.array([], dtype=np.int64)
    interior = signal[1:-1]
    left = signal[:-2]
    right = signal[2:]
    mask = (interior < left) & (interior < right)
    return np.where(mask)[0] + 1


def normalized_nn_spacings(positions: np.ndarray):
    """NN spacings normalized so mean = 1.

    Returns (spacings_array, raw_mean_spacing).
    """
    if len(positions) < 2:
        return np.array([]), 0.0
    diffs = np.diff(positions.astype(np.float64))
    raw_mean = float(diffs.mean())
    if raw_mean == 0:
        return np.array([]), 0.0
    return diffs / raw_mean, raw_mean


def wigner_gue_pdf(s):
    return (32.0 / math.pi ** 2) * s ** 2 * np.exp(-4.0 * s ** 2 / math.pi)


def build_wigner_gue_cdf(max_s: float = 10.0, n_grid: int = 10001):
    s = np.linspace(0.0, max_s, n_grid)
    pdf = wigner_gue_pdf(s)
    cdf = np.cumsum(pdf) * (s[1] - s[0])
    cdf /= cdf[-1]
    return s, cdf


def ks_vs_poisson(spacings: np.ndarray) -> float:
    def cdf(s):
        return 1.0 - np.exp(-np.maximum(s, 0.0))
    return float(spstats.kstest(spacings, cdf).statistic)


def ks_vs_gue(spacings: np.ndarray, cdf_grid) -> float:
    s_grid, cdf_vals = cdf_grid
    def cdf(s):
        return np.interp(np.maximum(s, 0.0), s_grid, cdf_vals)
    return float(spstats.kstest(spacings, cdf).statistic)


def block_bootstrap_ks(
    spacings: np.ndarray,
    cdf_grid,
    n_boot: int,
    block_length: int,
    rng: np.random.Generator,
):
    L = len(spacings)
    if L < max(block_length + 1, 5):
        return [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]

    ks_p_vals = []
    ks_g_vals = []
    max_start = L - block_length + 1
    n_blocks = int(math.ceil(L / block_length))

    for _ in range(n_boot):
        starts = rng.integers(0, max_start, size=n_blocks)
        chunks = [spacings[s: s + block_length] for s in starts]
        resample = np.concatenate(chunks)[:L]
        m = resample.mean()
        if m <= 0:
            continue
        resample = resample / m
        ks_p_vals.append(ks_vs_poisson(resample))
        ks_g_vals.append(ks_vs_gue(resample, cdf_grid))

    p_ci = [float(x) for x in np.percentile(ks_p_vals, [2.5, 50.0, 97.5])] if ks_p_vals else [0.0, 0.0, 0.0]
    g_ci = [float(x) for x in np.percentile(ks_g_vals, [2.5, 50.0, 97.5])] if ks_g_vals else [0.0, 0.0, 0.0]
    return p_ci, g_ci


def phase_randomize(signal: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Return a surrogate with the same power spectrum but randomized phases."""
    N = len(signal)
    fft = np.fft.rfft(signal)
    mag = np.abs(fft)
    phases = rng.uniform(0, 2 * math.pi, size=len(fft))
    phases[0] = 0.0
    if N % 2 == 0:
        phases[-1] = 0.0  # Nyquist must be real for real inverse
    surrogate_fft = mag * np.exp(1j * phases)
    return np.fft.irfft(surrogate_fft, n=N)


def surrogate_ks_ensemble(
    eps_notched: np.ndarray,
    n_surrogates: int,
    cdf_grid,
    rng: np.random.Generator,
):
    ks_p_list = []
    ks_g_list = []
    t0 = time.time()
    for i in range(n_surrogates):
        surr = phase_randomize(eps_notched, rng)
        minima = strict_local_minima_indices(surr)
        if len(minima) < 5:
            continue
        spacings, _ = normalized_nn_spacings(minima)
        if len(spacings) < 2:
            continue
        ks_p_list.append(ks_vs_poisson(spacings))
        ks_g_list.append(ks_vs_gue(spacings, cdf_grid))
        if (i + 1) % 10 == 0:
            print(f"    surrogate {i + 1}/{n_surrogates} ({time.time() - t0:.1f}s)", flush=True)
    return ks_p_list, ks_g_list


def fetch_zeta_zero_spacings(n_zeros: int):
    try:
        import mpmath  # noqa: E402
    except ImportError:
        print("mpmath not available — skipping ζ anchor")
        return None
    print(f"Computing first {n_zeros} Riemann ζ zeros via mpmath...")
    t0 = time.time()
    zeros = []
    for k in range(1, n_zeros + 1):
        z = mpmath.zetazero(k)
        zeros.append(float(z.imag))
        if k % 100 == 0:
            print(f"  {k} zeros ({time.time() - t0:.1f}s)", flush=True)
    zeros_arr = np.array(zeros, dtype=np.float64)
    diffs = np.diff(zeros_arr)
    local_means = 2 * math.pi / np.log(zeros_arr[:-1] / (2 * math.pi))
    return diffs / local_means


def render_figures(
    out_dir: Path,
    N: int,
    eps_raw: np.ndarray,
    eps_notched: np.ndarray,
    spacings: np.ndarray,
    ks_p: float,
    ks_g: float,
    boot_p_ci,
    boot_g_ci,
    surr_ks_p,
    surr_ks_g,
    zeta_norm,
    peaks_removed,
    run_label: str = "FFT-notched",
) -> dict:
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not available — skipping figures")
        return {}

    paths = {}

    # Fig 1: power spectrum before vs after notching
    fig, ax = plt.subplots(1, 1, figsize=(11, 5))
    freqs = np.fft.rfftfreq(len(eps_raw))
    pow_before = np.abs(np.fft.rfft(eps_raw)) ** 2
    pow_after = np.abs(np.fft.rfft(eps_notched)) ** 2
    mask = freqs > 0
    ax.loglog(freqs[mask], pow_before[mask], lw=0.35, alpha=0.7, label="before notch")
    ax.loglog(freqs[mask], pow_after[mask] + 1e-20, lw=0.35, alpha=0.7, label="after notch")
    ax.set_xlabel("frequency (cycles / sample; sample = step of 2 in n)")
    ax.set_ylabel("power")
    ax.set_title(f"Power spectrum of ε(n), before and after {run_label} (N={N:,})")
    ax.legend()
    fig.tight_layout()
    path = out_dir / f"fig1_power_spectrum_{N}.png"
    fig.savefig(path, dpi=110)
    plt.close(fig)
    paths["fig1"] = str(path)

    # Fig 2: NN spacing histogram
    fig, ax = plt.subplots(1, 1, figsize=(10, 6))
    bins = np.linspace(0, 4, 80)
    ax.hist(spacings, bins=bins, density=True, alpha=0.55, label="ε_notched NN spacings")
    s_range = np.linspace(0.005, 4, 400)
    ax.plot(s_range, np.exp(-s_range), "g--", lw=1.0, label="Poisson exp(-s)")
    ax.plot(s_range, wigner_gue_pdf(s_range), "r-", lw=1.2, label="GUE Wigner surmise")
    ax.set_xlabel("normalized spacing s")
    ax.set_ylabel("p(s)")
    ax.set_title(f"NN spacings of local minima, {run_label} ε (N={N:,}, {len(spacings) + 1:,} minima)")
    ax.legend()
    fig.tight_layout()
    path = out_dir / f"fig2_nn_hist_{N}.png"
    fig.savefig(path, dpi=110)
    plt.close(fig)
    paths["fig2"] = str(path)

    # Fig 3: KS bars vs surrogate clouds with bootstrap CIs
    fig, ax = plt.subplots(1, 1, figsize=(10, 6))
    xs = [0, 1]
    bar_heights = [ks_p, ks_g]
    colors = ["C0", "C1"]
    ax.bar(xs, bar_heights, width=0.55, alpha=0.75, color=colors,
           tick_label=["KS vs Poisson", "KS vs GUE"])
    # surrogate points
    if surr_ks_p:
        jitter_p = np.random.default_rng(1).uniform(-0.2, 0.2, len(surr_ks_p))
        ax.scatter(np.zeros(len(surr_ks_p)) + jitter_p, surr_ks_p,
                   s=18, alpha=0.55, color="gray", label="surrogates (P)")
    if surr_ks_g:
        jitter_g = np.random.default_rng(2).uniform(-0.2, 0.2, len(surr_ks_g))
        ax.scatter(np.ones(len(surr_ks_g)) + jitter_g, surr_ks_g,
                   s=18, alpha=0.55, color="orange", label="surrogates (G)")
    # bootstrap CIs
    ax.errorbar(
        [0], [ks_p],
        yerr=[[max(0.0, ks_p - boot_p_ci[0])], [max(0.0, boot_p_ci[2] - ks_p)]],
        fmt="none", color="black", capsize=7, lw=1.5,
    )
    ax.errorbar(
        [1], [ks_g],
        yerr=[[max(0.0, ks_g - boot_g_ci[0])], [max(0.0, boot_g_ci[2] - ks_g)]],
        fmt="none", color="black", capsize=7, lw=1.5,
    )
    ax.set_ylabel("KS statistic")
    ax.set_title(f"KS distances: {run_label} Goldbach residual (N={N:,})")
    ax.legend(loc="upper right")
    fig.tight_layout()
    path = out_dir / f"fig3_ks_{N}.png"
    fig.savefig(path, dpi=110)
    plt.close(fig)
    paths["fig3"] = str(path)

    # Fig 4: ζ anchor (if available)
    if zeta_norm is not None:
        fig, ax = plt.subplots(1, 1, figsize=(10, 6))
        ax.hist(zeta_norm, bins=bins, density=True, alpha=0.55, color="C3", label="ζ zero spacings")
        ax.plot(s_range, wigner_gue_pdf(s_range), "r-", lw=1.2, label="GUE Wigner")
        ax.plot(s_range, np.exp(-s_range), "g--", lw=1.0, label="Poisson")
        ax.set_xlabel("normalized spacing s")
        ax.set_ylabel("p(s)")
        ax.set_title(f"Riemann ζ zero spacings (reference anchor, {len(zeta_norm) + 1} zeros)")
        ax.legend()
        fig.tight_layout()
        path = out_dir / f"fig4_zeta_anchor_{N}.png"
        fig.savefig(path, dpi=110)
        plt.close(fig)
        paths["fig4"] = str(path)

    return paths


def write_markdown_note(
    out_path: Path,
    N: int,
    meta: dict,
    result: dict,
    fig_paths: dict,
    peaks_removed,
    power_before_ref,
    power_after_ref,
):
    lines = []
    lines.append("# FFT-notched Goldbach residual spacing statistics (Note 02)")
    lines.append("")
    lines.append(f"**Author:** Keel Tremor  ")
    lines.append(f"**Date (UTC):** {meta.get('utc', 'unknown')}  ")
    lines.append(f"**Code:** `goldeen/gue_note_02.py`  ")
    lines.append(f"**Git:** `{meta.get('git_sha', 'unknown')}`  ")
    lines.append("")
    lines.append("## What this is")
    lines.append("")
    lines.append(
        "A follow-up to Note 01. Note 01 used per-class-mean comb subtraction at "
        "M ∈ {30, 210, 2310} to clean the Pearson residual ε(n) = (r(n) − HL(n)) / √HL(n). "
        "That cleaning was insufficient: the residual retained its mod-6 alternating pattern, "
        "producing a discrete lattice NN spacing histogram indistinguishable from "
        "phase-randomized surrogates. "
        "Note 02 replaces the cleaning step with explicit **FFT-domain notching** — "
        "the top N power-spectrum peaks of ε(n) are zeroed out (plus a small window "
        "on each side), and the resulting notched signal ε_notched is analyzed with "
        "the same downstream pipeline (strict local minima, NN spacings, KS vs Poisson and "
        "GUE Wigner surmise, phase-randomized surrogates, block-bootstrap CIs)."
    )
    lines.append("")
    lines.append("**Not a proof. Not a claim of novelty about Goldbach.** The value is a "
                 "pinned protocol, pinned parameters, reproducible outputs, and honest interpretation.")
    lines.append("")
    lines.append("## Hardware / timing")
    lines.append("")
    lines.append(f"- **N:** {N:,}")
    lines.append(f"- **Seed:** {meta.get('seed')}")
    lines.append(f"- **Notch peaks:** {meta.get('n_notch_peaks')}  (each ±{meta.get('notch_window')} bin window)")
    lines.append(f"- **Surrogates:** {meta.get('n_surrogates')}")
    lines.append(f"- **Bootstrap draws:** {meta.get('n_bootstrap')}")
    lines.append(f"- **ζ zeros:** {meta.get('n_zeta')}")
    lines.append(f"- **Total wall time:** {meta.get('wall_seconds_total', 0):.1f}s")
    lines.append(f"- **Environment:** Python 3.13, numpy 2.x, scipy 1.x")
    lines.append("")
    lines.append("## Result")
    lines.append("")
    lines.append(f"- **Number of strict local minima of ε_notched:** {result['n_minima']:,}")
    lines.append(f"- **Mean raw spacing between minima:** {result['mean_raw_spacing']:.4f}")
    lines.append(f"- **KS vs Poisson:** {result['ks_poisson']:.4f}  "
                 f"(bootstrap 95% CI: [{result['bootstrap_ks_poisson_ci'][0]:.4f}, "
                 f"{result['bootstrap_ks_poisson_ci'][2]:.4f}])")
    lines.append(f"- **KS vs GUE Wigner:** {result['ks_gue']:.4f}  "
                 f"(bootstrap 95% CI: [{result['bootstrap_ks_gue_ci'][0]:.4f}, "
                 f"{result['bootstrap_ks_gue_ci'][2]:.4f}])")
    surr_p = result.get("surrogate_ks_poisson", [])
    surr_g = result.get("surrogate_ks_gue", [])
    if surr_p:
        lines.append(f"- **Surrogate KS Poisson:** mean {np.mean(surr_p):.4f}, "
                     f"std {np.std(surr_p):.4f}, range [{min(surr_p):.4f}, {max(surr_p):.4f}]")
    if surr_g:
        lines.append(f"- **Surrogate KS GUE:**     mean {np.mean(surr_g):.4f}, "
                     f"std {np.std(surr_g):.4f}, range [{min(surr_g):.4f}, {max(surr_g):.4f}]")
    lines.append("")

    lines.append("## Notch efficacy check")
    lines.append("")
    lines.append("Power at theoretical small-prime rational frequencies, before and after notching:")
    lines.append("")
    lines.append("| Frequency | Interpretation | Power before | Power after | Ratio |")
    lines.append("|---|---|---|---|---|")
    for name in power_before_ref:
        b = power_before_ref[name]
        a = power_after_ref.get(name, 0.0)
        ratio = a / b if b > 0 else 0.0
        lines.append(f"| {name} | small-prime comb | {b:.3e} | {a:.3e} | {ratio:.2e} |")
    lines.append("")

    lines.append("## Top notched peaks")
    lines.append("")
    lines.append("| Rank | Bin | Frequency (cyc/sample) | Period in n |")
    lines.append("|---|---|---|---|")
    for rank, (bin_idx, freq) in enumerate(peaks_removed[:15], 1):
        period_n = 2.0 / freq if freq > 0 else float("inf")
        lines.append(f"| {rank} | {bin_idx} | {freq:.6f} | {period_n:.3f} |")
    lines.append("")

    lines.append("## Figures")
    lines.append("")
    for key in ("fig1", "fig2", "fig3", "fig4"):
        if key in fig_paths:
            relative = Path(fig_paths[key]).relative_to(SCRIPT_DIR)
            lines.append(f"- **{key}:** `{relative}`")
    lines.append("")

    lines.append("## Interpretation")
    lines.append("")
    lines.append("(Auto-generated stub — edit by hand after inspection.)")
    lines.append("")
    lines.append("The notch-efficacy table above should show orders-of-magnitude drops "
                 "at the 1/3, 1/5, 1/7, 1/15, 1/21, 1/35 reference frequencies if the "
                 "top-peak notching successfully removed the small-prime comb. If the "
                 "mean raw spacing is no longer exactly 6 and the KS-vs-Poisson value "
                 "is no longer ≈ 0.49 (the Note 01 lattice signature), the cleaning worked. "
                 "If the KS values match the surrogate ensemble within bootstrap precision, "
                 "no structure is detected beyond what the notched power spectrum already "
                 "contains — which is the expected outcome and is a clean confirmation "
                 "of the r(n) = HL(n) × (small-prime comb) + white noise decomposition.")
    lines.append("")
    lines.append("Note on the grid-constraint baseline: strict local minima on any discrete "
                 "integer grid are subject to a structural non-zero minimum spacing (spacing 1 "
                 "is impossible), so some residual 'level-repulsion-like' shape is expected even "
                 "for pure random signals. The surrogate ensemble controls for this: surrogates "
                 "share the same grid constraint, so the real-vs-surrogate comparison is the only "
                 "meaningful test of whether ε_notched contains additional structure.")
    lines.append("")
    lines.append("## Caveats")
    lines.append("")
    lines.append("- The FFT-notching approach zeros a fixed number of top peaks (not a "
                 "theoretically motivated cutoff). A more principled version would zero "
                 "all bins within a specified spectral power threshold above the noise floor.")
    lines.append("- The top-peak selection is empirical — if the comb has more structure "
                 "than the top-N selected peaks capture, residual structure remains and the "
                 "cleaning is still imperfect.")
    lines.append("- Block bootstrap with block length 20 is a rough dependence-aware uncertainty; "
                 "the spacing process is not strictly stationary and the bootstrap should be "
                 "interpreted as indicative rather than exact.")
    lines.append("- Literature search was amateur; absence of a prior match is not proof of novelty.")
    lines.append("")

    out_path.write_text("\n".join(lines), encoding="utf-8")


def main(
    N: int = DEFAULT_N,
    seed: int = DEFAULT_SEED,
    n_surrogates: int = DEFAULT_N_SURROGATES,
    n_bootstrap: int = DEFAULT_N_BOOTSTRAP,
    n_zeta: int = DEFAULT_ZETA_ZEROS,
    n_notch_peaks: int = DEFAULT_N_NOTCH_PEAKS,
    notch_window: int = DEFAULT_NOTCH_WINDOW,
):
    rng = np.random.default_rng(seed)
    out_dir = SCRIPT_DIR / "out" / "note02"
    out_dir.mkdir(parents=True, exist_ok=True)

    t_start = time.time()
    print("=== Goldeen Note 02: FFT-notched GUE spacing test ===")
    print(f"N={N:,}  seed={seed}  surrogates={n_surrogates}  bootstrap={n_bootstrap}")
    print(f"notch: top {n_notch_peaks} peaks, window ±{notch_window} bins")
    print("")

    # 1. Build epsilon
    eps_raw, evens = compute_pearson_residual(N)
    print(f"  ε length: {len(eps_raw):,}")
    print(f"  ε mean={eps_raw.mean():.4f}  std={eps_raw.std():.4f}")

    # 2. Record power at reference arithmetic frequencies BEFORE notching
    reference_freqs = {
        "1/3 (mod 6)": 1.0 / 3,
        "1/5 (mod 10)": 1.0 / 5,
        "1/7 (mod 14)": 1.0 / 7,
        "1/15 (mod 30)": 1.0 / 15,
        "1/21 (mod 42)": 1.0 / 21,
        "1/35 (mod 70)": 1.0 / 35,
        "1/11 (mod 22)": 1.0 / 11,
    }
    fft_before = np.fft.rfft(eps_raw)
    pow_before = np.abs(fft_before) ** 2
    N_fft = len(eps_raw)
    print("\n[power at reference arithmetic frequencies, BEFORE notching]")
    power_before_ref = {}
    for name, f in reference_freqs.items():
        idx = int(round(f * N_fft))
        idx = min(idx, len(pow_before) - 1)
        val = float(pow_before[idx])
        power_before_ref[name] = val
        print(f"  {name:14s}  bin {idx:8d}  power {val:.3e}")

    # 3. Notch
    print(f"\n[notching top {n_notch_peaks} peaks, window ±{notch_window}]")
    eps_notched, peaks_removed = fft_notch_top_peaks(eps_raw, n_notch_peaks, notch_window)
    print(f"  notched {len(peaks_removed)} peaks")
    print("  top 10 notched peaks:")
    for i, (bin_idx, freq) in enumerate(peaks_removed[:10], 1):
        period_n = 2.0 / freq if freq > 0 else float("inf")
        print(f"    {i:2d}. bin {bin_idx:8d}  freq {freq:.6f}  period in n ≈ {period_n:.3f}")

    # 4. Power after notching
    fft_after = np.fft.rfft(eps_notched)
    pow_after = np.abs(fft_after) ** 2
    print("\n[power at reference frequencies, AFTER notching]")
    power_after_ref = {}
    for name, f in reference_freqs.items():
        idx = int(round(f * N_fft))
        idx = min(idx, len(pow_after) - 1)
        val = float(pow_after[idx])
        power_after_ref[name] = val
        ratio = val / (power_before_ref[name] + 1e-30)
        print(f"  {name:14s}  {power_before_ref[name]:.3e} -> {val:.3e}  ({ratio:.2e})")

    # 5. Local minima + NN spacings
    minima_idx = strict_local_minima_indices(eps_notched)
    n_minima = len(minima_idx)
    print(f"\n[local minima of ε_notched]")
    print(f"  count: {n_minima:,}")
    spacings, mean_raw = normalized_nn_spacings(minima_idx)
    print(f"  mean raw spacing: {mean_raw:.4f}")
    if len(spacings) > 0:
        print(f"  normalized mean: {spacings.mean():.4f}  std: {spacings.std():.4f}")

    # 6. KS tests
    cdf_grid = build_wigner_gue_cdf()
    ks_p = ks_vs_poisson(spacings) if len(spacings) else 0.0
    ks_g = ks_vs_gue(spacings, cdf_grid) if len(spacings) else 0.0
    print(f"\n[KS tests]")
    print(f"  KS vs Poisson: {ks_p:.4f}")
    print(f"  KS vs GUE:     {ks_g:.4f}")

    # 7. Bootstrap
    print(f"\n[block bootstrap: {n_bootstrap} draws, block length {DEFAULT_BLOCK_LENGTH}]")
    t_boot = time.time()
    boot_p_ci, boot_g_ci = block_bootstrap_ks(
        spacings, cdf_grid, n_bootstrap, DEFAULT_BLOCK_LENGTH, rng
    )
    print(f"  done in {time.time() - t_boot:.1f}s")
    print(f"  KS Poisson CI: [{boot_p_ci[0]:.4f}, {boot_p_ci[1]:.4f}, {boot_p_ci[2]:.4f}]")
    print(f"  KS GUE CI:     [{boot_g_ci[0]:.4f}, {boot_g_ci[1]:.4f}, {boot_g_ci[2]:.4f}]")

    # 8. Surrogates
    print(f"\n[phase-randomized surrogates: {n_surrogates}]")
    t_surr = time.time()
    surr_ks_p, surr_ks_g = surrogate_ks_ensemble(eps_notched, n_surrogates, cdf_grid, rng)
    print(f"  done in {time.time() - t_surr:.1f}s ({len(surr_ks_p)} valid)")
    if surr_ks_p:
        print(f"  Surrogate KS Poisson: mean={np.mean(surr_ks_p):.4f} "
              f"std={np.std(surr_ks_p):.4f}")
        print(f"  Surrogate KS GUE:     mean={np.mean(surr_ks_g):.4f} "
              f"std={np.std(surr_ks_g):.4f}")

    # 9. Zeta zeros
    zeta_norm = fetch_zeta_zero_spacings(n_zeta)

    # 10. Serialize
    result = {
        "N": N,
        "seed": seed,
        "n_notch_peaks": n_notch_peaks,
        "notch_window": notch_window,
        "n_minima": int(n_minima),
        "mean_raw_spacing": float(mean_raw),
        "ks_poisson": float(ks_p),
        "ks_gue": float(ks_g),
        "bootstrap_ks_poisson_ci": boot_p_ci,
        "bootstrap_ks_gue_ci": boot_g_ci,
        "surrogate_ks_poisson": surr_ks_p,
        "surrogate_ks_gue": surr_ks_g,
        "top_notched_peaks": [
            {"bin": int(b), "freq": float(f)} for b, f in peaks_removed[:30]
        ],
        "power_before_notch": power_before_ref,
        "power_after_notch": power_after_ref,
    }
    json_path = out_dir / f"gue_note_02_{N}.json"
    json_path.write_text(json.dumps(result, indent=2))
    print(f"\nwrote {json_path}")

    # 11. Figures
    print("\n[rendering figures]")
    fig_paths = render_figures(
        out_dir, N, eps_raw, eps_notched, spacings,
        ks_p, ks_g, boot_p_ci, boot_g_ci,
        surr_ks_p, surr_ks_g, zeta_norm, peaks_removed,
        run_label="FFT-notched",
    )
    for k, v in fig_paths.items():
        print(f"  {k}: {v}")

    # 12. Meta
    try:
        git_sha = subprocess.check_output(
            ["git", "rev-parse", "--short", "HEAD"], cwd=str(SCRIPT_DIR.parent),
        ).decode().strip()
    except Exception:
        git_sha = "unknown"
    meta = {
        "N": N,
        "seed": seed,
        "n_surrogates": n_surrogates,
        "n_bootstrap": n_bootstrap,
        "n_zeta": n_zeta,
        "n_notch_peaks": n_notch_peaks,
        "notch_window": notch_window,
        "git_sha": git_sha,
        "wall_seconds_total": time.time() - t_start,
        "utc": datetime.now(timezone.utc).isoformat(),
        "paths": fig_paths,
    }
    meta_path = out_dir / "gue_note_02_meta.json"
    meta_path.write_text(json.dumps(meta, indent=2))
    print(f"wrote {meta_path}")

    # 13. Markdown note
    note_path = SCRIPT_DIR / "notes" / "goldeen_note_02_fft_notched.md"
    note_path.parent.mkdir(parents=True, exist_ok=True)
    write_markdown_note(
        note_path, N, meta, result, fig_paths,
        peaks_removed, power_before_ref, power_after_ref,
    )
    print(f"wrote {note_path}")

    print(f"\n[total wall time: {time.time() - t_start:.1f}s]")
    print("done.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--N", type=int, default=DEFAULT_N)
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    parser.add_argument("--surrogates", type=int, default=DEFAULT_N_SURROGATES)
    parser.add_argument("--bootstrap", type=int, default=DEFAULT_N_BOOTSTRAP)
    parser.add_argument("--zeta", type=int, default=DEFAULT_ZETA_ZEROS)
    parser.add_argument("--notch-peaks", type=int, default=DEFAULT_N_NOTCH_PEAKS)
    parser.add_argument("--notch-window", type=int, default=DEFAULT_NOTCH_WINDOW)
    args = parser.parse_args()
    main(
        N=args.N,
        seed=args.seed,
        n_surrogates=args.surrogates,
        n_bootstrap=args.bootstrap,
        n_zeta=args.zeta,
        n_notch_peaks=args.notch_peaks,
        notch_window=args.notch_window,
    )
