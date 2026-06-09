"""Counting game sandbox — bottom-up constructive sieve (incremental DP).

Engine maintains a single running DP over the CURRENT active builder set:
  dp[k][t] = number of distinct k-subsets of active builders summing to t
Adding a builder: for k desc, for t desc, dp[k][t] += dp[k-1][t-b]
Removing a builder (reverse): for k asc, for t asc, dp[k][t] -= dp[k-1][t-b]

At step n, we look up dp[k][n] for k in 2..max_arity BEFORE adding n.

Modes:
  distinct   : active = all prior builders; legal iff sum(dp[2..]) > 0
  pair       : active = all prior builders; legal iff dp[2][n] > 0
  charged    : each new builder has finite charges; when drained, removed
  cooldown   : after a builder is used (appears in the chosen sample), it
               locks for W steps, during which it's removed from active

All modes use the same non_builder rule: N = k*x for k>=2, x in pool.
"""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from dataclasses import dataclass

import numpy as np


# ---------- Incremental DP ----------


class SubsetSumDP:
    """Incremental distinct subset-sum DP using numpy for speed."""

    def __init__(self, limit: int, max_arity: int):
        self.limit = limit
        self.max_arity = max_arity
        self.dp = np.zeros((max_arity + 1, limit + 1), dtype=np.int64)
        self.dp[0, 0] = 1
        self.active: set[int] = set()

    def add(self, b: int) -> None:
        if b in self.active or b > self.limit:
            if b > self.limit:
                self.active.add(b)
            return
        self.active.add(b)
        dp = self.dp
        for k in range(self.max_arity, 0, -1):
            dp[k, b:] += dp[k - 1, : self.limit + 1 - b]

    def remove(self, b: int) -> None:
        if b not in self.active:
            return
        self.active.discard(b)
        if b > self.limit:
            return
        dp = self.dp
        for k in range(1, self.max_arity + 1):
            dp[k, b:] -= dp[k - 1, : self.limit + 1 - b]

    def ways(self, n: int) -> list[int]:
        """Return [ways_0, ways_1, ..., ways_max_arity] for target n."""
        return [int(self.dp[k, n]) for k in range(self.max_arity + 1)]


def first_decomposition(n: int, active: set[int], arity: int) -> tuple[int, ...]:
    """Return one distinct multiset of size `arity` from `active` summing to `n`.

    Fast path: uses set membership for the last element. Complexity:
      arity=2 : O(B)
      arity=3 : O(B)  (iterate b1, look up n-b1-b2 via hash)
      arity=4 : O(B^2)
      arity=k : O(B^(k-2))
    """
    sorted_b = sorted(b for b in active if 2 <= b <= n)
    B = len(sorted_b)
    if arity < 2 or B < arity:
        return ()
    if arity == 2:
        for i, b1 in enumerate(sorted_b):
            c = n - b1
            if c <= b1:
                break
            if c in active:
                return (b1, c)
        return ()
    if arity == 3:
        for i, b1 in enumerate(sorted_b):
            rem = n - b1
            if rem <= 2 * b1:
                break
            # find b2 > b1 such that (rem - b2) > b2 and (rem - b2) in active
            for j in range(i + 1, B):
                b2 = sorted_b[j]
                c = rem - b2
                if c <= b2:
                    break
                if c in active:
                    return (b1, b2, c)
        return ()
    if arity == 4:
        for i, b1 in enumerate(sorted_b):
            r1 = n - b1
            if r1 <= 3 * b1:
                break
            for j in range(i + 1, B):
                b2 = sorted_b[j]
                r2 = r1 - b2
                if r2 <= 2 * b2:
                    break
                for k in range(j + 1, B):
                    b3 = sorted_b[k]
                    c = r2 - b3
                    if c <= b3:
                        break
                    if c in active:
                        return (b1, b2, b3, c)
        return ()
    # arity >= 5 : fall back to recursive search
    def rec(target: int, idx: int, chosen: list[int]) -> tuple[int, ...] | None:
        if len(chosen) == arity:
            return tuple(chosen) if target == 0 else None
        for i in range(idx, B):
            b = sorted_b[i]
            if b > target:
                break
            chosen.append(b)
            r = rec(target - b, i + 1, chosen)
            if r is not None:
                return r
            chosen.pop()
        return None
    return rec(n, 0, []) or ()


# ---------- Rule classifier ----------


def classify_action(
    *,
    status: str,
    same_count: int,
    n: int,
    pool: list[int],
    sample: tuple[int, ...],
    min_arity: int,
) -> tuple[str, str]:
    if status == "non_builder":
        for x in pool:
            if x >= 2 and n % x == 0 and n // x >= 2:
                return "self_iter", f"{x}*{n // x}"
        return "self_iter", "?"
    if status == "axiomatic":
        return "axiomatic", "insert_atom"
    if min_arity == 2:
        return "distinct_pair", "+".join(map(str, sample))
    if min_arity == 3:
        return "distinct_triple", "+".join(map(str, sample))
    if min_arity >= 4:
        return f"distinct_{min_arity}", "+".join(map(str, sample))
    return "unknown", ""


# ---------- Shape row ----------


@dataclass
class Row:
    n: int
    status: str
    is_prime: int
    is_even: int
    action: str = ""
    action_detail: str = ""
    ways_2: int = 0
    ways_3: int = 0
    ways_4: int = 0
    ways_5: int = 0
    ways_6: int = 0
    ways_total_distinct: int = 0
    ways_same: int = 0
    p_pair: float = 0.0
    p_hit_density: float = 0.0
    min_arity: int = 0
    max_arity_seen: int = 0
    n_builders_avail: int = 0
    n_pool_avail: int = 0
    sample: tuple[int, ...] = ()
    smallest_builder_in_sample: int = 0
    largest_builder_in_sample: int = 0
    needs_arity_gt_2: int = 0
    axiomatic_flag: int = 0


# ---------- Engine ----------


def run(
    limit: int,
    *,
    mode: str = "distinct",
    start_charges: int = 1,
    starters_infinite: bool = True,
    cooldown_window: int = 5,
    max_arity: int = 6,
    starters: tuple[int, ...] = (2, 3),
) -> list[Row]:
    starter_list = sorted(set(starters))
    pool: list[int] = list(starter_list)
    builders: list[int] = list(starter_list)
    INF = float("inf")
    charges: dict[int, float] = {
        s: INF if starters_infinite else start_charges
        for s in starter_list
    }
    # cooldown: builder -> step at which it unlocks
    locked_until: dict[int, int] = {}
    dp = SubsetSumDP(limit, max_arity)
    for s in starter_list:
        if s >= 1:  # allow 1 as a builder; exclude 0 (addition identity, breaks DP)
            dp.add(s)
    usage_counter: Counter[int] = Counter()

    rows: list[Row] = []
    for v in starter_list:
        rows.append(
            Row(
                n=v,
                status="builder",
                is_prime=int(is_prime(v)) if v >= 2 else 0,
                is_even=1 if v % 2 == 0 else 0,
                action="starter",
                action_detail="seed",
            )
        )

    starter_set = set(starter_list)
    for n in range(2, limit + 1):
        if n in starter_set:
            continue  # already seeded as a starter row
        # cooldown: unlock any builders whose cooldown expired
        if mode == "cooldown":
            expired = [b for b, u in locked_until.items() if u <= n]
            for b in expired:
                dp.add(b)
                del locked_until[b]

        # same-parts: count divisors x of n with 2 <= x <= n/2. After the pool
        # has filled in (n >= 4), this equals "n is composite" — every such x
        # will be in the pool for n >= 4. O(sqrt n) per step.
        same_count = 0
        i = 2
        while i * i <= n:
            if n % i == 0:
                same_count += 1  # x = i
                q = n // i
                if q != i and q >= 2 and q <= n // 2:
                    same_count += 1  # x = q
            i += 1

        W = dp.ways(n)

        if mode == "pair":
            decisive = W[2]
        else:
            decisive = sum(W[2 : max_arity + 1])

        if same_count > 0:
            status = "non_builder"
        elif decisive > 0:
            status = "builder"
        else:
            status = "axiomatic"

        min_arity = 0
        for k in range(2, max_arity + 1):
            if (mode != "pair" or k == 2) and W[k] > 0:
                min_arity = k
                break
        max_arity_seen = 0
        for k in range(max_arity, 1, -1):
            if W[k] > 0:
                max_arity_seen = k
                break

        sample: tuple[int, ...] = ()
        if status == "builder" and min_arity > 0:
            sample = first_decomposition(n, dp.active, min_arity)

        action, action_detail = classify_action(
            status=status,
            same_count=same_count,
            n=n,
            pool=pool,
            sample=sample,
            min_arity=min_arity,
        )

        nb_avail = len(dp.active)
        denom_pairs = nb_avail * (nb_avail - 1) // 2 if nb_avail >= 2 else 0
        p_pair = (W[2] / denom_pairs) if denom_pairs > 0 else 0.0
        p_hit_density = (
            sum(W[2 : max_arity + 1]) / nb_avail if nb_avail > 0 else 0.0
        )

        rows.append(
            Row(
                n=n,
                status=status,
                is_prime=int(is_prime(n)),
                is_even=int(n % 2 == 0),
                action=action,
                action_detail=action_detail,
                ways_2=W[2],
                ways_3=W[3],
                ways_4=W[4] if max_arity >= 4 else 0,
                ways_5=W[5] if max_arity >= 5 else 0,
                ways_6=W[6] if max_arity >= 6 else 0,
                ways_total_distinct=sum(W[2 : max_arity + 1]),
                ways_same=same_count,
                p_pair=p_pair,
                p_hit_density=p_hit_density,
                min_arity=min_arity,
                max_arity_seen=max_arity_seen,
                n_builders_avail=nb_avail,
                n_pool_avail=len(pool),
                sample=sample,
                smallest_builder_in_sample=min(sample) if sample else 0,
                largest_builder_in_sample=max(sample) if sample else 0,
                needs_arity_gt_2=int(W[2] == 0 and sum(W[3 : max_arity + 1]) > 0),
                axiomatic_flag=int(status == "axiomatic"),
            )
        )

        for b in sample:
            usage_counter[b] += 1

        pool.append(n)
        if status in ("builder", "axiomatic"):
            builders.append(n)
            dp.add(n)
            charges[n] = INF if (n in (2, 3) and starters_infinite) else start_charges

            # post-decomposition effects
            if mode == "charged" and sample:
                largest = max(sample)
                if charges[largest] != INF:
                    charges[largest] -= 1
                    if charges[largest] <= 0:
                        dp.remove(largest)

            if mode == "cooldown" and sample:
                for b in sample:
                    if b in dp.active and b not in starter_set:  # starters immune
                        dp.remove(b)
                        locked_until[b] = n + cooldown_window

    # stash usage counter on last row for retrieval
    rows[-1].__dict__["_usage_counter"] = usage_counter
    return rows


# ---------- helpers ----------


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n < 4:
        return True
    if n % 2 == 0:
        return False
    i = 3
    while i * i <= n:
        if n % i == 0:
            return False
        i += 2
    return True


def summarize(rows: list[Row]) -> dict:
    bs = [r.n for r in rows if r.status == "builder"]
    ax = [r.n for r in rows if r.status == "axiomatic"]
    nb = [r.n for r in rows if r.status == "non_builder"]
    primes = [r.n for r in rows if r.is_prime]
    union = sorted(bs + ax)
    first_needs_3 = next(
        (r.n for r in rows if r.status == "builder" and r.needs_arity_gt_2), None
    )
    from collections import Counter
    arity_dist = Counter()
    for r in rows:
        if r.is_prime and r.status == "builder":
            arity_dist[r.min_arity] += 1
        elif r.is_prime and r.status == "axiomatic":
            arity_dist[0] += 1
    return {
        "n_builders": len(bs),
        "n_axiomatic": len(ax),
        "n_non_builders": len(nb),
        "axiomatic_first_50": ax[:50],
        "n_axiomatic_total": len(ax),
        "union_equals_primes": union == primes,
        "primes_not_in_union": [p for p in primes if p not in union][:20],
        "non_primes_in_union": [x for x in union if not is_prime(x)][:20],
        "first_arity_gt_2_break": first_needs_3,
        "prime_arity_dist": dict(arity_dist),
    }


COLUMNS = [
    "n", "status", "is_prime", "is_even",
    "action", "action_detail",
    "ways_2", "ways_3", "ways_4", "ways_5", "ways_6",
    "ways_total_distinct", "ways_same",
    "p_pair", "p_hit_density",
    "min_arity", "max_arity_seen",
    "n_builders_avail", "n_pool_avail",
    "sample",
    "smallest_builder_in_sample", "largest_builder_in_sample",
    "needs_arity_gt_2", "axiomatic_flag",
]


def dump_csv(rows: list[Row], path: str) -> None:
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(COLUMNS)
        for r in rows:
            w.writerow(
                [
                    r.n, r.status, r.is_prime, r.is_even,
                    r.action, r.action_detail,
                    r.ways_2, r.ways_3, r.ways_4, r.ways_5, r.ways_6,
                    r.ways_total_distinct, r.ways_same,
                    f"{r.p_pair:.6f}", f"{r.p_hit_density:.4f}",
                    r.min_arity, r.max_arity_seen,
                    r.n_builders_avail, r.n_pool_avail,
                    "+".join(map(str, r.sample)),
                    r.smallest_builder_in_sample, r.largest_builder_in_sample,
                    r.needs_arity_gt_2, r.axiomatic_flag,
                ]
            )


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=200)
    ap.add_argument(
        "--mode",
        choices=["distinct", "pair", "charged", "cooldown"],
        default="distinct",
    )
    ap.add_argument("--charges", type=int, default=1)
    ap.add_argument("--cooldown", type=int, default=5)
    ap.add_argument("--no-starters-infinite", action="store_true")
    ap.add_argument("--max-arity", type=int, default=6)
    ap.add_argument("--starters", type=str, default="2,3",
                    help="Comma-separated starter pool, e.g. '1,2,3' or '3,5' or '3,4'")
    ap.add_argument("--csv", type=str, default=None)
    args = ap.parse_args()
    starters = tuple(int(x) for x in args.starters.split(",") if x.strip())

    rows = run(
        args.limit,
        mode=args.mode,
        start_charges=args.charges,
        starters_infinite=not args.no_starters_infinite,
        cooldown_window=args.cooldown,
        max_arity=args.max_arity,
        starters=starters,
    )
    s = summarize(rows)
    print(f"MODE={args.mode}  N<={args.limit}  max_arity={args.max_arity}")
    if args.mode == "cooldown":
        print(f"  cooldown_window={args.cooldown}")
    if args.mode == "charged":
        print(f"  start_charges={args.charges}")
    print(f"  builders     : {s['n_builders']}")
    print(f"  axiomatic    : {s['n_axiomatic_total']}")
    print(f"  axiomatic[:50]: {s['axiomatic_first_50']}")
    print(f"  non-builders : {s['n_non_builders']}")
    print(f"  union == primes ? {s['union_equals_primes']}")
    if s["primes_not_in_union"]:
        print(f"  primes NOT in union: {s['primes_not_in_union']}")
    if s["non_primes_in_union"]:
        print(f"  non-primes in union: {s['non_primes_in_union']}")
    print(f"  first prime needing arity>2: {s['first_arity_gt_2_break']}")
    print(f"  prime arity distribution: {s['prime_arity_dist']}")
    uc = getattr(rows[-1], "_usage_counter", None)
    if uc:
        top = uc.most_common(15)
        total = sum(uc.values())
        print(f"  top builders by sample-usage (total uses={total}):")
        for b, c in top:
            pct = 100 * c / total
            print(f"    {b:6d}  used {c:5d}x  ({pct:5.2f}%)")
        # primes requiring arity >= 4 (interesting outliers)
        high_arity = [
            r.n for r in rows
            if r.is_prime and r.min_arity >= 4
        ]
        if high_arity:
            print(f"  primes with min_arity>=4 ({len(high_arity)}): {high_arity[:30]}")
    if args.csv:
        dump_csv(rows, args.csv)
        print(f"  wrote {args.csv}")


if __name__ == "__main__":
    main()
