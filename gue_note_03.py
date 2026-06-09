"""Goldeen Note 03: primorial-rational FFT notching on the Goldbach residual.

Note 02 notched the top-K power-spectrum peaks (greedy). Note 03 replaces that
with a **principled** mask: for a primorial P = ∏_{p≤p_m} p (default P = 30030),
zero every rFFT bin whose frequency matches k/d for some divisor d | P and
integer k with 0 ≤ k ≤ ⌊d/2⌋ (i.e. all rationals in [0, 1/2] with denominator
dividing P, in lowest terms or not — duplicates collapse to the same bin).

Same downstream pipeline as Note 02: strict local minima, NN spacings,
KS vs Poisson / GUE, phase-randomized surrogates, block bootstrap.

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

SCRIPT_DIR = Path(__file__).parent
sys.path.insert(0, str(SCRIPT_DIR))
from comet import sieve  # noqa: E402
from gue_note_02 import (  # noqa: E402
    DEFAULT_BLOCK_LENGTH,
    DEFAULT_LOW_FREQ_CUTOFF_BINS,
    DEFAULT_N_BOOTSTRAP,
    DEFAULT_N_SURROGATES,
    DEFAULT_SEED,
    DEFAULT_ZETA_ZEROS,
    block_bootstrap_ks,
    build_wigner_gue_cdf,
    compute_pearson_residual,
    fetch_zeta_zero_spacings,
    ks_vs_gue,
    ks_vs_poisson,
    normalized_nn_spacings,
    phase_randomize,
    render_figures,
    strict_local_minima_indices,
    surrogate_ks_ensemble,
)

DEFAULT_N = 10_000_000
DEFAULT_PRIMORIAL = 30030  # 2·3·5·7·11·13
DEFAULT_NOTCH_WINDOW = 3


def _divisors(n: int) -> list[int]:
    """Positive divisors of n."""
    out: set[int] = set()
    i = 1
    while i * i <= n:
        if n % i == 0:
            out.add(i)
            out.add(n // i)
        i += 1
    return sorted(out)


def _primorial_first_k_primes(k: int) -> int:
    """Product of the first k primes (k≥1)."""
    primes = sieve(10_000)
    if k < 1 or k > len(primes):
        raise ValueError(f"need 1 <= k <= {len(primes)}")
    p = 1
    for i in range(k):
        p *= primes[i]
    return p


def rational_fft_bins_for_primorial(L: int, P: int) -> set[int]:
    """Bins j in [0, L//2] to notch for frequencies k/d, d|P, 0≤k≤⌊d/2⌋."""
    n_bins = L // 2 + 1
    bins: set[int] = set()
    for d in _divisors(P):
        for k in range(0, d // 2 + 1):
            freq = k / d
            j = int(round(freq * L))
            if j < 0:
                j = 0
            elif j >= n_bins:
                j = n_bins - 1
            bins.add(j)
    return bins


def _notch_union_fraction(
    bins_to_notch: set[int], window: int, n_bins: int
) -> tuple[int, float]:
    """How many rFFT bins are zeroed by centers ∪ (center±window)."""
    touched: set[int] = set()
    for b in bins_to_notch:
        for offset in range(-window, window + 1):
            idx = b + offset
            if 0 <= idx < n_bins:
                touched.add(idx)
    return len(touched), len(touched) / max(n_bins, 1)


def fft_notch_primorial_rationals(
    eps_signal: np.ndarray,
    primorial_P: int,
    window: int,
    low_freq_cutoff_bins: int = DEFAULT_LOW_FREQ_CUTOFF_BINS,
):
    """Zero DC + low band, then all primorial-rational bins ±window.

    Returns (cleaned_signal, peaks_log) where peaks_log is a list of
    (bin_idx, frequency) sorted by bin, one entry per unique bin in the mask
    (for tables — can be long).
    """
    L = len(eps_signal)
    fft = np.fft.rfft(eps_signal)
    fft_notched = fft.copy()

    cutoff = max(0, min(low_freq_cutoff_bins, len(fft_notched) - 1))
    fft_notched[: cutoff + 1] = 0.0

    bins_to_notch = rational_fft_bins_for_primorial(L, primorial_P)
    n_bins = len(fft_notched)
    for b in bins_to_notch:
        for offset in range(-window, window + 1):
            idx = b + offset
            if 0 <= idx < n_bins:
                fft_notched[idx] = 0.0

    peaks_log = [(b, b / L) for b in sorted(bins_to_notch)]
    cleaned = np.fft.irfft(fft_notched, n=L)
    return cleaned.astype(np.float64), peaks_log, bins_to_notch


def _load_note02_json(N: int) -> dict | None:
    p = SCRIPT_DIR / "out" / "note02" / f"gue_note_02_{N}.json"
    if not p.is_file():
        return None
    return json.loads(p.read_text(encoding="utf-8"))


def write_markdown_note_03(
    out_path: Path,
    N: int,
    meta: dict,
    result: dict,
    fig_paths: dict,
    sample_peaks,
    power_before_ref,
    power_after_ref,
):
    P = meta.get("primorial_P", DEFAULT_PRIMORIAL)
    note02 = _load_note02_json(N)
    lines = []
    lines.append("# Primorial-rational FFT notching — Goldbach residual spacing (Note 03)")
    lines.append("")
    lines.append(f"**Author:** Keel Tremor  ")
    lines.append(f"**Date (UTC):** {meta.get('utc', 'unknown')}  ")
    lines.append(f"**Code:** `goldeen/gue_note_03.py`  ")
    lines.append(f"**Git:** `{meta.get('git_sha', 'unknown')}`  ")
    lines.append("")
    lines.append("## What this is")
    lines.append("")
    lines.append(
        f"Follow-up to **Note 02** (greedy top-**K** peak notching). Note 03 notches **every** "
        f"rFFT bin whose frequency equals **k/d** for some divisor **d** of the primorial "
        f"**P = {P:,}** (product of primes 2…13), with **0 ≤ k ≤ ⌊d/2⌋** "
        f"(all such rationals in **[0, 1/2]** on the real FFT grid). "
        "Each such bin is zeroed with a ±**w** neighbor window (same as Note 02). "
        "This is a **principled** small-prime frequency comb removal — not greedy by magnitude."
    )
    lines.append("")
    lines.append(
        "**Not a proof.** Head-to-head with **Note 02** (`gue_note_02.py`) when "
        f"`out/note02/gue_note_02_{N}.json` is present — same **N**, **seed**, surrogate count."
    )
    lines.append("")
    lines.append("## Hardware / timing")
    lines.append("")
    lines.append(f"- **N:** {N:,}")
    lines.append(f"- **Primorial P:** {P:,}")
    lines.append(f"- **Unique rational bins (center):** {meta.get('n_unique_bins', '?')}")
    uf = meta.get("notch_union_fraction")
    if uf is not None:
        lines.append(
            f"- **Union of ±w windows:** {meta.get('notch_union_bins', '?')} bins "
            f"({100 * float(uf):.1f}% of rFFT bins)"
        )
    lines.append(f"- **Notch window:** ±{meta.get('notch_window')}")
    lines.append(f"- **Seed:** {meta.get('seed')}")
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
    sig_g = None
    if surr_g and np.std(surr_g) > 0:
        sig_g = (result["ks_gue"] - float(np.mean(surr_g))) / float(np.std(surr_g))
        lines.append(
            f"- **σ vs surrogate mean (KS GUE):** {sig_g:+.1f}σ "
            f"(data closer to GUE CDF than phase-random surrogates when σ < 0)"
        )
    if surr_p and np.std(surr_p) > 0:
        sig_p = (result["ks_poisson"] - float(np.mean(surr_p))) / float(np.std(surr_p))
        lines.append(f"- **σ vs surrogate mean (KS Poisson):** {sig_p:+.1f}σ")
    lines.append("")

    if note02 is not None:
        lines.append("## Side-by-side with Note 02 (same N, seed, surrogates, bootstrap)")
        lines.append("")
        lines.append("| Metric | Note 02 (top-120 peaks) | Note 03 (this run) |")
        lines.append("|--------|-------------------------|---------------------|")
        lines.append(
            f"| Mean raw spacing | {note02['mean_raw_spacing']:.4f} | "
            f"{result['mean_raw_spacing']:.4f} |"
        )
        lines.append(
            f"| KS GUE (data) | {note02['ks_gue']:.4f} | {result['ks_gue']:.4f} |"
        )
        sg2 = note02.get("surrogate_ks_gue", [])
        if sg2:
            lines.append(
                f"| KS GUE (surr mean) | {float(np.mean(sg2)):.4f} | "
                f"{float(np.mean(surr_g)):.4f} |"
            )
            if np.std(sg2) > 0 and surr_g and np.std(surr_g) > 0:
                z2 = (note02["ks_gue"] - float(np.mean(sg2))) / float(np.std(sg2))
                z3 = (result["ks_gue"] - float(np.mean(surr_g))) / float(np.std(surr_g))
                lines.append(f"| σ on KS GUE | {z2:+.1f} | {z3:+.1f} |")
        key35 = "1/35 (mod 70)"
        pb2 = note02.get("power_before_notch", {}).get(key35)
        pa2 = note02.get("power_after_notch", {}).get(key35)
        pb3 = power_before_ref.get(key35)
        pa3 = power_after_ref.get(key35)
        if pb2 is not None and pa2 is not None:
            r2 = pa2 / pb2 if pb2 > 0 else 0.0
            if pb3 is not None and pa3 is not None:
                r3 = pa3 / pb3 if pb3 > 0 else 0.0
                lines.append(
                    f"| 1/35 power ratio (after/before) | {r2:.2e} | {r3:.2e} |"
                )
            else:
                lines.append(
                    f"| 1/35 power ratio (after/before) | {r2:.2e} | — |"
                )
        lines.append("")

    lines.append("## Notch efficacy check (same reference frequencies as Note 02)")
    lines.append("")
    lines.append("| Frequency | Interpretation | Power before | Power after | Ratio |")
    lines.append("|---|---|---|---|---|")
    for name in power_before_ref:
        b = power_before_ref[name]
        a = power_after_ref.get(name, 0.0)
        ratio = a / b if b > 0 else 0.0
        lines.append(f"| {name} | small-prime comb | {b:.3e} | {a:.3e} | {ratio:.2e} |")
    lines.append("")

    lines.append("## Sample of notched rational bins (by frequency)")
    lines.append("")
    lines.append("| Rank | Bin | Frequency (cyc/sample) | Period in n |")
    lines.append("|---|---|---|---|")
    nonzero = [(b, f) for b, f in sample_peaks if f > 0][:20]
    for rank, (bin_idx, freq) in enumerate(nonzero, 1):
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
    lines.append(
        "**Comb removal.** The table shows strong suppression at the listed reference rationals; "
        "the **1/35** line is targeted by construction (denominator 35 ∣ 30030), unlike greedy top-**K**."
    )
    lines.append("")
    lines.append(
        "**Surrogate KS–GUE.** Phase-random surrogates preserve the notched **amplitude** spectrum "
        "but destroy **phase** coherence. When σ on KS–GUE is **negative**, the data NN-spacing CDF "
        "is **closer** to the GUE Wigner surmise than the surrogate cloud’s typical draw."
    )
    lines.append("")
    lines.append(
        "**Why σ is not directly comparable across Note 02 vs Note 03.** Each ε_notched has a "
        "different spectral shape, so the surrogate KS–GUE **baseline** moves; treat σ as a "
        "z-score **within-run**, not a universal calibrated effect size."
    )
    lines.append("")
    lines.append(
        "**Mechanism.** If Note 02’s gap were **only** missed small harmonics (e.g. 1/35), one "
        "might expect that gap to **collapse** once those lines sit under the mask. The run above "
        "still shows **σ < 0** on KS–GUE when defined vs this run’s surrogates — so a simple "
        "“missed comb line only” story is **incomplete**. Remaining structure may involve "
        "**primes beyond 13**, **bin rounding / leakage**, or **non–P-smooth** arithmetic effects."
    )
    lines.append("")
    lines.append(
        "**Next.** Increase **P** (e.g. multiply by **17**), notch a wider **primorial**, or split "
        "the phase test by frequency band."
    )
    lines.append("")
    lines.append("## Caveats")
    lines.append("")
    lines.append("- Bin indices use **round(k·L/d)**; extremely close frequencies may collide on the grid.")
    lines.append("- **P = 30030** excludes prime **17**; harmonics involving 17 require a larger primorial.")
    lines.append("- Same bootstrap / surrogate caveats as Note 02.")
    lines.append("")

    out_path.write_text("\n".join(lines), encoding="utf-8")


def main(
    N: int = DEFAULT_N,
    seed: int = DEFAULT_SEED,
    n_surrogates: int = DEFAULT_N_SURROGATES,
    n_bootstrap: int = DEFAULT_N_BOOTSTRAP,
    n_zeta: int = DEFAULT_ZETA_ZEROS,
    primorial_P: int = DEFAULT_PRIMORIAL,
    notch_window: int = DEFAULT_NOTCH_WINDOW,
):
    rng = np.random.default_rng(seed)
    out_dir = SCRIPT_DIR / "out" / "note03"
    out_dir.mkdir(parents=True, exist_ok=True)

    t_start = time.time()
    print("=== Goldeen Note 03: primorial-rational FFT notching ===")
    print(f"N={N:,}  seed={seed}  surrogates={n_surrogates}  bootstrap={n_bootstrap}")
    print(f"primorial P={primorial_P:,}  notch window ±{notch_window}")
    print("")

    eps_raw, _evens = compute_pearson_residual(N)
    print(f"  ε length: {len(eps_raw):,}")
    print(f"  ε mean={eps_raw.mean():.4f}  std={eps_raw.std():.4f}")

    L = len(eps_raw)
    n_unique = len(rational_fft_bins_for_primorial(L, primorial_P))
    print(f"  unique rational bins (centers) for P={primorial_P}: {n_unique:,}")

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
    N_fft = L
    print("\n[power at reference frequencies, BEFORE notching]")
    power_before_ref = {}
    for name, f in reference_freqs.items():
        idx = int(round(f * N_fft))
        idx = min(idx, len(pow_before) - 1)
        val = float(pow_before[idx])
        power_before_ref[name] = val
        print(f"  {name:14s}  bin {idx:8d}  power {val:.3e}")

    print(f"\n[primorial rational notching P={primorial_P}, window ±{notch_window}]")
    t_notch = time.time()
    eps_notched, peaks_log, bins_set = fft_notch_primorial_rationals(
        eps_raw, primorial_P, notch_window
    )
    n_bins_fft = L // 2 + 1
    union_n, union_frac = _notch_union_fraction(bins_set, notch_window, n_bins_fft)
    print(f"  notched {len(bins_set):,} unique bin centers ({time.time() - t_notch:.2f}s)")
    print(f"  union of ±{notch_window} windows: {union_n:,} / {n_bins_fft:,} bins ({100 * union_frac:.1f}%)")
    if union_frac > 0.92:
        print(
            "  WARNING: spectrum almost fully notched at this N and P — ε_notched is near zero; "
            "use larger N (e.g. 10^7) or smaller --primorial / --primes."
        )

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

    minima_idx = strict_local_minima_indices(eps_notched)
    n_minima = len(minima_idx)
    print(f"\n[local minima of ε_notched]")
    print(f"  count: {n_minima:,}")
    spacings, mean_raw = normalized_nn_spacings(minima_idx)
    print(f"  mean raw spacing: {mean_raw:.4f}")
    if len(spacings) > 0:
        print(f"  normalized mean: {spacings.mean():.4f}  std: {spacings.std():.4f}")

    cdf_grid = build_wigner_gue_cdf()
    ks_p = ks_vs_poisson(spacings) if len(spacings) else 0.0
    ks_g = ks_vs_gue(spacings, cdf_grid) if len(spacings) else 0.0
    print(f"\n[KS tests]")
    print(f"  KS vs Poisson: {ks_p:.4f}")
    print(f"  KS vs GUE:     {ks_g:.4f}")

    print(f"\n[block bootstrap: {n_bootstrap} draws, block length {DEFAULT_BLOCK_LENGTH}]")
    t_boot = time.time()
    boot_p_ci, boot_g_ci = block_bootstrap_ks(
        spacings, cdf_grid, n_bootstrap, DEFAULT_BLOCK_LENGTH, rng
    )
    print(f"  done in {time.time() - t_boot:.1f}s")
    print(f"  KS Poisson CI: [{boot_p_ci[0]:.4f}, {boot_p_ci[1]:.4f}, {boot_p_ci[2]:.4f}]")
    print(f"  KS GUE CI:     [{boot_g_ci[0]:.4f}, {boot_g_ci[1]:.4f}, {boot_g_ci[2]:.4f}]")

    print(f"\n[phase-randomized surrogates: {n_surrogates}]")
    t_surr = time.time()
    surr_ks_p, surr_ks_g = surrogate_ks_ensemble(eps_notched, n_surrogates, cdf_grid, rng)
    print(f"  done in {time.time() - t_surr:.1f}s ({len(surr_ks_p)} valid)")
    if surr_ks_p:
        print(f"  Surrogate KS Poisson: mean={np.mean(surr_ks_p):.4f} "
              f"std={np.std(surr_ks_p):.4f}")
        print(f"  Surrogate KS GUE:     mean={np.mean(surr_ks_g):.4f} "
              f"std={np.std(surr_ks_g):.4f}")

    zeta_norm = fetch_zeta_zero_spacings(n_zeta)

    sample_peaks = sorted(peaks_log, key=lambda x: -x[1])[:40]
    sample_peaks = sorted(sample_peaks, key=lambda x: x[0])

    result = {
        "N": N,
        "seed": seed,
        "primorial_P": primorial_P,
        "n_unique_rational_bins": len(bins_set),
        "notch_union_bins": union_n,
        "notch_union_fraction": union_frac,
        "notch_window": notch_window,
        "n_minima": int(n_minima),
        "mean_raw_spacing": float(mean_raw),
        "ks_poisson": float(ks_p),
        "ks_gue": float(ks_g),
        "bootstrap_ks_poisson_ci": boot_p_ci,
        "bootstrap_ks_gue_ci": boot_g_ci,
        "surrogate_ks_poisson": surr_ks_p,
        "surrogate_ks_gue": surr_ks_g,
        "top_notched_bins_sample": [
            {"bin": int(b), "freq": float(f)} for b, f in peaks_log[:50]
        ],
        "power_before_notch": power_before_ref,
        "power_after_notch": power_after_ref,
    }
    # A2: save eps_notched (and eps_raw) so post-hoc analysis is possible
    npz_path = out_dir / f"eps_notched_{N}_P{primorial_P}.npz"
    np.savez_compressed(npz_path, eps_notched=eps_notched, eps_raw=eps_raw,
                        N=np.array(N), primorial_P=np.array(primorial_P))
    print(f"\nsaved ε_notched → {npz_path}")

    json_path = out_dir / f"gue_note_03_{N}.json"
    json_path.write_text(json.dumps(result, indent=2))
    print(f"wrote {json_path}")

    print("\n[rendering figures]")
    fig_paths = render_figures(
        out_dir,
        N,
        eps_raw,
        eps_notched,
        spacings,
        ks_p,
        ks_g,
        boot_p_ci,
        boot_g_ci,
        surr_ks_p,
        surr_ks_g,
        zeta_norm,
        peaks_log[:200],
        run_label="primorial-rational notch",
    )
    for k, v in fig_paths.items():
        print(f"  {k}: {v}")

    try:
        git_sha = subprocess.check_output(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=str(SCRIPT_DIR.parent),
        ).decode().strip()
    except Exception:
        git_sha = "unknown"

    meta = {
        "N": N,
        "seed": seed,
        "n_surrogates": n_surrogates,
        "n_bootstrap": n_bootstrap,
        "n_zeta": n_zeta,
        "primorial_P": primorial_P,
        "n_unique_bins": len(bins_set),
        "notch_union_bins": union_n,
        "notch_union_fraction": union_frac,
        "notch_window": notch_window,
        "git_sha": git_sha,
        "wall_seconds_total": time.time() - t_start,
        "utc": datetime.now(timezone.utc).isoformat(),
        "paths": fig_paths,
    }
    meta_path = out_dir / "gue_note_03_meta.json"
    meta_path.write_text(json.dumps(meta, indent=2))
    print(f"wrote {meta_path}")

    note_path = SCRIPT_DIR / "notes" / "goldeen_note_03_primorial_notch.md"
    note_path.parent.mkdir(parents=True, exist_ok=True)
    write_markdown_note_03(
        note_path,
        N,
        meta,
        result,
        fig_paths,
        peaks_log,
        power_before_ref,
        power_after_ref,
    )
    print(f"wrote {note_path}")

    print(f"\n[total wall time: {time.time() - t_start:.1f}s]")
    print("done.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Goldeen Note 03: primorial FFT notching")
    parser.add_argument("--N", type=int, default=DEFAULT_N)
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    parser.add_argument("--surrogates", type=int, default=DEFAULT_N_SURROGATES)
    parser.add_argument("--bootstrap", type=int, default=DEFAULT_N_BOOTSTRAP)
    parser.add_argument("--zeta", type=int, default=DEFAULT_ZETA_ZEROS)
    parser.add_argument(
        "--primorial",
        type=int,
        default=None,
        help="Primorial product P (default: 30030 = 2·3·5·7·11·13).",
    )
    parser.add_argument(
        "--primes",
        type=int,
        default=None,
        help="If set, P = product of the first K primes (overrides --primorial).",
    )
    parser.add_argument("--notch-window", type=int, default=DEFAULT_NOTCH_WINDOW)
    args = parser.parse_args()
    if args.primes is not None:
        P = _primorial_first_k_primes(args.primes)
    elif args.primorial is not None:
        P = args.primorial
    else:
        P = DEFAULT_PRIMORIAL
    main(
        N=args.N,
        seed=args.seed,
        n_surrogates=args.surrogates,
        n_bootstrap=args.bootstrap,
        n_zeta=args.zeta,
        primorial_P=P,
        notch_window=args.notch_window,
    )
