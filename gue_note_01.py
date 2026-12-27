"""Goldeen Note 01 — comb-subtracted Pearson residual ε(n), local-minima spacings, KS vs Poisson/GUE, surrogates.

Locked protocol (see goldeen/notes/goldeen_note_01_gue_spacing.md). Not a proof — empirical probe.

Run (headline N = 10^7, long):
  py -3 goldeen/gue_note_01.py

Quick test:
  py -3 goldeen/gue_note_01.py --N 500000 --n-surrogates 20 --n-bootstrap 100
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

from comet import goldbach_r, hardy_littlewood_upto, sieve
from gue import (
    fetch_zeta_zero_spacings,
    nearest_neighbor_spacings,
    pair_correlation,
    wigner_gue,
)

EPS0 = 1e-9
MODS = (30, 210, 2310)
BLOCK_LEN = 20


def _git_short() -> str:
    try:
        return (
            subprocess.check_output(
                ["git", "rev-parse", "--short", "HEAD"],
                cwd=Path(__file__).resolve().parent,
                stderr=subprocess.DEVNULL,
                text=True,
            ).strip()
        )
    except Exception:
        return ""


def _cdf_gue():
    s_grid = np.linspace(0, 10, 10001)
    pdf_gue = wigner_gue(s_grid)
    cdf_gue_grid = np.cumsum(pdf_gue) * (s_grid[1] - s_grid[0])
    cdf_gue_grid /= cdf_gue_grid[-1]

    def cdf_gue(s):
        return np.interp(np.maximum(s, 0), s_grid, cdf_gue_grid)

    return cdf_gue


def _cdf_poisson():
    def cdf_poisson(s):
        return 1 - np.exp(-np.maximum(s, 0))

    return cdf_poisson


def compute_epsilon(N: int, primes_small: list[int] | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """evens, r_vals, epsilon Pearson residual."""
    del primes_small  # kept for call-site compatibility; HL is now vectorized
    print(f"computing goldbach_r up to N={N:,} ...", flush=True)
    t0 = time.perf_counter()
    r_arr = goldbach_r(N)
    t1 = time.perf_counter()
    print(f"  goldbach_r done in {t1 - t0:.2f}s", flush=True)
    evens = np.arange(4, N + 1, 2, dtype=np.int64)
    r_vals = np.asarray(r_arr, dtype=np.float64)[evens]
    hl_vals = hardy_littlewood_upto(N)[evens]
    denom = np.sqrt(np.maximum(hl_vals, EPS0))
    eps = (r_vals - hl_vals) / denom
    return evens, r_vals, eps


def comb_subtract_eps(eps: np.ndarray, evens: np.ndarray, M: int) -> np.ndarray:
    """Per-residue class mean of ε on n mod M; subtract from ε."""
    k = (evens % M).astype(np.int64)
    sums = np.bincount(k, weights=eps, minlength=M)
    cnt = np.bincount(k, minlength=M)
    means = sums / np.maximum(cnt, 1)
    return eps - means[k]


def strict_local_minima_positions(evens: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Strict interior local minima: y[i] < y[i-1] and y[i] < y[i+1]."""
    y = np.asarray(y, dtype=np.float64)
    if len(y) < 3:
        return np.array([], dtype=np.float64)
    m = (y[1:-1] < y[:-2]) & (y[1:-1] < y[2:])
    return evens[1:-1][m].astype(np.float64)


def phase_randomize(x: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Preserve |rFFT| (power spectrum), randomize phases; real output."""
    X = np.fft.rfft(x)
    n = len(x)
    mag = np.abs(X)
    ph = rng.uniform(0, 2 * np.pi, len(X))
    ph[0] = 0.0
    if n % 2 == 0:
        ph[-1] = 0.0
    Y = mag * np.exp(1j * ph)
    Y[0] = mag[0]
    if n % 2 == 0:
        Y[-1] = mag[-1]
    return np.fft.irfft(Y, n=n)


def ks_pair(nn: np.ndarray, cdf_p, cdf_g):
    from scipy import stats as spstats

    nn = np.asarray(nn, dtype=np.float64)
    if len(nn) < 3:
        return float("nan"), float("nan")
    ks_p = spstats.kstest(nn, cdf_p).statistic
    ks_g = spstats.kstest(nn, cdf_g).statistic
    return float(ks_p), float(ks_g)


def block_bootstrap_ks(
    nn: np.ndarray,
    cdf_p,
    cdf_g,
    rng: np.random.Generator,
    n_boot: int = 500,
    block: int = BLOCK_LEN,
) -> dict:
    """Non-overlapping block resampling of normalized spacings; KS on each resample."""
    from scipy import stats as spstats

    x = np.asarray(nn, dtype=np.float64)
    L = len(x)
    nan3 = (float("nan"), float("nan"), float("nan"))
    if L < block * 2:
        return {"ks_poisson": nan3, "ks_gue": nan3}
    n_bl = L // block
    pad = n_bl * block
    xp = x[:pad].reshape(n_bl, block)
    rows = xp.shape[0]
    kp, kg = [], []
    for _ in range(n_boot):
        pick = rng.integers(0, rows, size=rows)
        samp = xp[pick].ravel()
        m = float(samp.mean())
        if m == 0:
            continue
        samp = samp / m
        kp.append(spstats.kstest(samp, cdf_p).statistic)
        kg.append(spstats.kstest(samp, cdf_g).statistic)
    a, b = np.array(kp, dtype=np.float64), np.array(kg, dtype=np.float64)

    def tri(z: np.ndarray) -> tuple[float, float, float]:
        return (
            float(np.nanpercentile(z, 2.5)),
            float(np.nanpercentile(z, 50)),
            float(np.nanpercentile(z, 97.5)),
        )

    return {"ks_poisson": tri(a), "ks_gue": tri(b)}


def run_surrogates(
    eps_clean: np.ndarray,
    evens: np.ndarray,
    cdf_p,
    cdf_g,
    rng: np.random.Generator,
    n_surrogates: int,
) -> dict:
    ks_p_s = []
    ks_g_s = []
    for i in range(n_surrogates):
        sur = phase_randomize(eps_clean, rng)
        pos = strict_local_minima_positions(evens, sur)
        if len(pos) < 5:
            ks_p_s.append(float("nan"))
            ks_g_s.append(float("nan"))
            continue
        nn, _ = nearest_neighbor_spacings(pos)
        kp, kg = ks_pair(nn, cdf_p, cdf_g)
        ks_p_s.append(kp)
        ks_g_s.append(kg)
        if (i + 1) % max(1, n_surrogates // 10) == 0:
            print(f"    surrogate {i+1}/{n_surrogates}", flush=True)
    return {
        "ks_poisson": [float(x) for x in ks_p_s if not math.isnan(x)],
        "ks_gue": [float(x) for x in ks_g_s if not math.isnan(x)],
    }


def analyze_M(
    M: int,
    evens: np.ndarray,
    eps: np.ndarray,
    cdf_p,
    cdf_g,
    rng: np.random.Generator,
    n_surrogates: int,
    n_bootstrap: int,
) -> dict:
    print(f"=== M = {M} ===", flush=True)
    eps_m = comb_subtract_eps(eps, evens, M)
    pos = strict_local_minima_positions(evens, eps_m)
    print(f"  local minima count: {len(pos)}", flush=True)
    if len(pos) < 5:
        return {"M": M, "error": "too_few_minima"}
    nn, mean_raw = nearest_neighbor_spacings(pos)
    ks_p, ks_g = ks_pair(nn, cdf_p, cdf_g)
    print(f"  KS vs Poisson: {ks_p:.4f}  vs GUE: {ks_g:.4f}", flush=True)
    print(f"  block bootstrap ({n_bootstrap} draws, block {BLOCK_LEN}) ...", flush=True)
    boot = block_bootstrap_ks(nn, cdf_p, cdf_g, rng, n_boot=n_bootstrap, block=BLOCK_LEN)
    print(f"  surrogates ({n_surrogates}) ...", flush=True)
    sur = run_surrogates(eps_m, evens, cdf_p, cdf_g, rng, n_surrogates)
    edges, r2 = pair_correlation(pos, bins=60, max_x=5.0)
    centers = (edges[:-1] + edges[1:]) / 2
    return {
        "M": M,
        "n_minima": int(len(pos)),
        "mean_raw_spacing": float(mean_raw),
        "ks_poisson": float(ks_p),
        "ks_gue": float(ks_g),
        "bootstrap_ks_poisson_ci": list(boot.get("ks_poisson", (math.nan, math.nan, math.nan))),
        "bootstrap_ks_gue_ci": list(boot.get("ks_gue", (math.nan, math.nan, math.nan))),
        "surrogate_ks_poisson": sur["ks_poisson"],
        "surrogate_ks_gue": sur["ks_gue"],
        "pair_correlation": {"edges": edges.tolist(), "centers": centers.tolist(), "R2": r2.tolist()},
    }


def save_npz(out_dir: Path, N: int, evens: np.ndarray, r_vals: np.ndarray, eps: np.ndarray) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / f"r_eps_{N}.npz"
    np.savez_compressed(path, N=N, evens=evens, r_vals=r_vals, eps=eps)
    print(f"wrote {path}", flush=True)
    return path


def write_figures(
    out_dir: Path,
    N: int,
    evens: np.ndarray,
    eps: np.ndarray,
    eps_30: np.ndarray,
    results_by_M: dict,
    zeta_nn: np.ndarray,
) -> dict[str, Path]:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    paths: dict[str, Path] = {}
    # Fig 1: window
    lo, hi = 50_000, min(55_000, N)
    mask = (evens >= lo) & (evens <= hi)
    fig, ax = plt.subplots(figsize=(11, 4))
    ax.plot(evens[mask], eps[mask], lw=0.6, alpha=0.7, label="ε(n) Pearson")
    ax.plot(evens[mask], eps_30[mask], lw=0.6, alpha=0.8, label="ε after comb M=30")
    ax.set_title(f"ε and comb-subtracted (M=30), n ∈ [{lo},{hi}]")
    ax.legend()
    ax.set_xlabel("n")
    p1 = out_dir / f"fig1_eps_window_{N}.png"
    fig.tight_layout()
    fig.savefig(p1, dpi=140)
    plt.close()
    paths["fig1"] = p1

    # Fig 2: NN histograms for each M + Poisson/GUE PDF
    cdf_p = _cdf_poisson()
    cdf_g = _cdf_gue()
    s_grid = np.linspace(0.01, 4, 400)
    pdf_p = np.exp(-s_grid)
    pdf_g = wigner_gue(s_grid)
    fig, axes = plt.subplots(1, 3, figsize=(14, 4))
    for ax, M in zip(axes, MODS):
        key = str(M)
        if key not in results_by_M or "error" in results_by_M[key]:
            ax.set_title(f"M={M} (no data)")
            continue
        eps_m = comb_subtract_eps(eps, evens, M)
        pos = strict_local_minima_positions(evens, eps_m)
        nn, _ = nearest_neighbor_spacings(pos)
        ax.hist(nn, bins=50, density=True, alpha=0.55, color="C0", label="NN spacings")
        ax.plot(s_grid, pdf_p, "g--", lw=1, label="Poisson")
        ax.plot(s_grid, pdf_g, "r-", lw=1, label="GUE Wigner")
        ax.set_title(f"M={M}, minima={len(pos)}")
        ax.set_xlim(0, 4)
        ax.legend(fontsize=7)
    fig.suptitle("Normalized NN spacings of local minima after comb subtract")
    p2 = out_dir / f"fig2_nn_hist_{N}.png"
    fig.tight_layout()
    fig.savefig(p2, dpi=140)
    plt.close()
    paths["fig2"] = p2

    # Fig 3: KS bars + surrogate clouds (simplified: table-style plot)
    fig, ax = plt.subplots(figsize=(9, 5))
    xs = np.arange(len(MODS))
    w = 0.25
    kp_main = [results_by_M[str(M)].get("ks_poisson", float("nan")) for M in MODS]
    kg_main = [results_by_M[str(M)].get("ks_gue", float("nan")) for M in MODS]
    ax.bar(xs - w / 2, kp_main, w, label="KS Poisson (data)")
    ax.bar(xs + w / 2, kg_main, w, label="KS GUE (data)")
    for i, M in enumerate(MODS):
        d = results_by_M[str(M)]
        sp = d.get("surrogate_ks_poisson", [])
        sg = d.get("surrogate_ks_gue", [])
        if sp:
            ax.scatter([i - 0.15] * len(sp), sp, color="gray", s=8, alpha=0.35, zorder=0)
        if sg:
            ax.scatter([i + 0.15] * len(sg), sg, color="orange", s=8, alpha=0.35, zorder=0)
    ax.set_xticks(xs)
    ax.set_xticklabels([f"M={M}" for M in MODS])
    ax.set_ylabel("KS statistic")
    ax.set_title("KS distances (bars=data; gray/orange=surrogate draws)")
    ax.legend()
    p3 = out_dir / f"fig3_ks_{N}.png"
    fig.tight_layout()
    fig.savefig(p3, dpi=140)
    plt.close()
    paths["fig3"] = p3

    # Fig 4: zeta zeros NN
    fig, ax = plt.subplots(figsize=(7, 4))
    if len(zeta_nn):
        ax.hist(zeta_nn, bins=50, density=True, alpha=0.6, color="C3", label="ζ zero NN (norm.)")
        ax.plot(s_grid, pdf_g, "r-", lw=1.2, label="GUE Wigner")
        ax.legend()
    else:
        ax.text(0.5, 0.5, "ζ zeros unavailable", ha="center", va="center", transform=ax.transAxes)
    ax.set_title("Riemann ζ zero spacings — RMT reference (not a Goldbach null)")
    p4 = out_dir / f"fig4_zeta_anchor_{N}.png"
    fig.tight_layout()
    fig.savefig(p4, dpi=140)
    plt.close()
    paths["fig4"] = p4

    return paths


def _rel_to_repo(p: Path) -> str:
    repo = Path(__file__).resolve().parent
    try:
        return p.resolve().relative_to(repo).as_posix()
    except ValueError:
        return str(p)


def write_note(
    note_path: Path,
    N: int,
    wall_eps: float,
    machine: str,
    git_sha: str,
    results_by_M: dict,
    paths: dict[str, Path],
    zeta_len: int,
) -> None:
    lines = [
        f"# Spacing statistics of comb-subtracted Goldbach residuals (empirical note)",
        f"",
        f"**Author:** Keel Tremor  ",
        f"**Date (UTC):** {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M')}  ",
        f"**Code:** `goldeen/gue_note_01.py`  ",
        f"**Git:** `{git_sha or 'unknown'}`  ",
        f"",
        f"## What this is",
        f"",
        f"An amateur, reproducible execution of a **locked protocol** (Pearson residual ε(n), independent comb subtraction at M ∈ {{30, 210, 2310}}, strict local minima, NN spacings normalized to mean 1, KS vs Poisson and Wigner GUE surmise, phase-randomized surrogates, block bootstrap on KS). **Not a proof** and not claimed as a novel theorem — the value is pinned parameters + controls + outputs.",
        f"",
        f"## Hardware / timing",
        f"",
        f"- **N:** {N:,}",
        f"- **Wall time to build ε(n):** {wall_eps:.2f}s (FFT `r(n)` + HL loop + Pearson residual; excludes surrogates/ζ/figures)",
        f"- **Environment:** {machine}",
        f"",
        f"## Residual and comb structure",
        f"",
        f"- ε(n) = (r(n) − HL(n)) / √(max(HL(n), ε₀)), ε₀ = {EPS0:g}.",
        f"- Three **separate** analyses at M = 30, 210, 2310 (each recomputes class means on ε).",
        f"- Local minima: strict interior minima on the even grid (no smoothing).",
        f"",
        f"## Results (KS distances)",
        f"",
        f"| M | minima | KS vs Poisson | KS vs GUE |",
        f"|---|--------|----------------|-----------|",
    ]
    for M in MODS:
        d = results_by_M.get(str(M), {})
        if "error" in d:
            lines.append(f"| {M} | — | — | — |")
            continue
        lines.append(
            f"| {M} | {d.get('n_minima', '—')} | {d.get('ks_poisson', float('nan')):.4f} | {d.get('ks_gue', float('nan')):.4f} |"
        )
    lines += [
        f"",
        f"Block bootstrap CIs (2.5%, 50%, 97.5%) on KS are in `out/note01/gue_note_01_M*.json`.",
        f"",
        f"## Figures",
        f"",
        f"- Fig 1 (window): `{_rel_to_repo(paths['fig1'])}`",
        f"- Fig 2 (NN histograms): `{_rel_to_repo(paths['fig2'])}`",
        f"- Fig 3 (KS + surrogates): `{_rel_to_repo(paths['fig3'])}`",
        f"- Fig 4 (ζ reference): `{_rel_to_repo(paths['fig4'])}`",
        f"",
        f"## Interpretation (honest ceiling)",
        f"",
        f"If KS tracks the **surrogate ensemble**, the spacing test is largely explained by our cleaning + minima definition + finite-N effects. If it tracks **Poisson** more closely than **GUE**, that is the boring and expected outcome consistent with arithmetic structure + noise. **GUE is not claimed as the null for Goldbach** — it is a reference shape from ζ zeros (Fig 4).",
        f"",
        f"## Caveats",
        f"",
        f"- Literature search was amateur; absence of a match is not proof of novelty.",
        f"- Pair correlation from `gue.py` is exploratory only.",
        f"- Block bootstrap is a rough dependence-aware uncertainty, not exact.",
        f"",
    ]
    note_path.parent.mkdir(parents=True, exist_ok=True)
    note_path.write_text("\n".join(lines), encoding="utf-8")
    print(f"wrote {note_path}", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser(description="Goldeen Note 01 — GUE spacing probe")
    ap.add_argument("--N", type=int, default=10_000_000, help="even range endpoint (compute r(n) for n<=N)")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--n-surrogates", type=int, default=100)
    ap.add_argument("--n-bootstrap", type=int, default=500)
    ap.add_argument("--out", type=Path, default=None, help="output directory (default goldeen/out/note01)")
    ap.add_argument("--skip-r", action="store_true", help="load existing npz for N from out dir")
    args = ap.parse_args()
    out_dir = args.out or Path(__file__).parent / "out" / "note01"
    out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)
    cdf_p = _cdf_poisson()
    cdf_g = _cdf_gue()

    N = args.N
    primes_small = sieve(int(N**0.5) + 1)
    npz_path = out_dir / f"r_eps_{N}.npz"

    if args.skip_r and npz_path.is_file():
        print(f"loading {npz_path}", flush=True)
        data = np.load(npz_path, allow_pickle=False)
        evens = data["evens"]
        r_vals = data["r_vals"]
        eps = data["eps"]
        wall_r = 0.0
    else:
        t0 = time.perf_counter()
        evens, r_vals, eps = compute_epsilon(N, primes_small)
        wall_r = time.perf_counter() - t0
        save_npz(out_dir, N, evens, r_vals, eps)

    eps_30 = comb_subtract_eps(eps, evens, 30)

    results_by_M: dict[str, dict] = {}
    for M in MODS:
        res = analyze_M(
            M,
            evens,
            eps,
            cdf_p,
            cdf_g,
            rng,
            n_surrogates=args.n_surrogates,
            n_bootstrap=args.n_bootstrap,
        )
        results_by_M[str(M)] = res
        jpath = out_dir / f"gue_note_01_M{M}.json"
        jpath.write_text(json.dumps(res, indent=2), encoding="utf-8")
        print(f"wrote {jpath}", flush=True)

    print("computing ζ zero spacings (500 zeros) ...", flush=True)
    zeta_nn = fetch_zeta_zero_spacings(500)
    if zeta_nn is None:
        zeta_nn = np.array([])
    else:
        zeta_nn = np.asarray(zeta_nn, dtype=np.float64)

    paths = write_figures(out_dir, N, evens, eps, eps_30, results_by_M, zeta_nn)

    git_sha = _git_short()
    machine = f"Python {sys.version.split()[0]}, numpy {np.__version__}"
    note_path = Path(__file__).parent / "notes" / "goldeen_note_01_gue_spacing.md"
    write_note(
        note_path,
        N,
        wall_r,
        machine,
        git_sha,
        results_by_M,
        paths,
        len(zeta_nn),
    )

    meta = {
        "N": N,
        "seed": args.seed,
        "n_surrogates": args.n_surrogates,
        "n_bootstrap": args.n_bootstrap,
        "git_sha": git_sha,
        "wall_seconds_build_epsilon": wall_r,
        "utc": datetime.now(timezone.utc).isoformat(),
        "paths": {k: str(v) for k, v in paths.items()},
    }
    (out_dir / "gue_note_01_meta.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print("done.", flush=True)


if __name__ == "__main__":
    main()
