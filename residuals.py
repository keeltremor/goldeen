"""Residual structure of r(n) vs Hardy-Littlewood prediction.

Questions:
1. Does r(n)/HL(n) concentrate around 1? (H-L claim: yes, asymptotically.)
2. Is the lower envelope (smallest r(n)) pulling away from zero, or flirting with it?
3. Are near-misses (small r(n)) clustered in residue classes mod small primes?
"""
from __future__ import annotations
from pathlib import Path
from comet import goldbach_r, hardy_littlewood, sieve


def analyze(N: int = 500_000) -> None:
    print(f"computing r(n) up to N={N}...")
    r = goldbach_r(N)
    primes_small = sieve(int(N**0.5) + 1)

    evens = list(range(4, N + 1, 2))
    r_vals = [int(r[n]) for n in evens]
    hl_vals = [hardy_littlewood(n, primes_small) for n in evens]
    ratios = [rv / hv if hv > 0 else 0.0 for rv, hv in zip(r_vals, hl_vals)]

    try:
        import numpy as np
        ratios_np = np.array(ratios[10:])  # skip boundary noise
        print(f"r(n)/HL(n) — mean={ratios_np.mean():.4f} std={ratios_np.std():.4f}")
        print(f"                min={ratios_np.min():.4f} max={ratios_np.max():.4f}")
        print(f"                median={np.median(ratios_np):.4f}")
        lower_env_n, lower_env_r = [], []
        window = 1000
        for i in range(0, len(evens), window):
            chunk = r_vals[i : i + window]
            if chunk:
                j = chunk.index(min(chunk))
                lower_env_n.append(evens[i + j])
                lower_env_r.append(min(chunk))
        print(f"lower envelope: {len(lower_env_n)} points, min={min(lower_env_r)} at n={lower_env_n[lower_env_r.index(min(lower_env_r))]}")
    except ImportError:
        print("numpy missing — skipping stats")
        return

    # near-miss residue classes
    sorted_by_r = sorted(range(len(evens)), key=lambda i: r_vals[i])
    bottom_1pct = sorted_by_r[: max(10, len(evens) // 100)]
    near_miss_ns = [evens[i] for i in bottom_1pct]
    print(f"\nbottom 1% smallest r(n): {len(near_miss_ns)} points")
    for mod in (6, 10, 30):
        buckets = {}
        for n in near_miss_ns:
            buckets[n % mod] = buckets.get(n % mod, 0) + 1
        total = len(near_miss_ns)
        uniform = total / mod
        print(f"  mod {mod}: {sorted(buckets.items())} (uniform={uniform:.1f})")

    try:
        import matplotlib.pyplot as plt
        out = Path(__file__).parent / f"residuals_{N}.png"
        fig, axes = plt.subplots(2, 1, figsize=(12, 9))
        axes[0].scatter(evens[10:], ratios[10:], s=0.2, alpha=0.3)
        axes[0].axhline(1.0, color="red", lw=0.6)
        axes[0].set_xlabel("n")
        axes[0].set_ylabel("r(n) / HL(n)")
        axes[0].set_title("ratio to Hardy–Littlewood")
        axes[0].set_ylim(0, 3)
        axes[1].plot(lower_env_n, lower_env_r, lw=0.6)
        axes[1].set_xlabel("n")
        axes[1].set_ylabel("min r(n) per window of 1000")
        axes[1].set_title("lower envelope of Goldbach comet")
        axes[1].set_yscale("log")
        fig.tight_layout()
        fig.savefig(out, dpi=120)
        print(f"\nwrote {out}")
    except ImportError:
        pass


if __name__ == "__main__":
    import sys
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 500_000
    analyze(N)
