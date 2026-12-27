# Reproducible results

This note records a review run of the computational claims. It is a finite check, not a proof.

## What the code computes

1. **Distinct-smaller-prime covering of primes.** For a prime `p`, `m_d<(p)` is the least `k >= 2` such that `p` is a sum of `k` distinct primes all `< p`. `counting_game/verify_coverage.py` checks the rules `R_A` (`p = 2 + (p-2)`) and `R_B` (`p = 3 + M + L` with distinct primes `M, L >= 5`) for every prime in `[19, N]`.
2. **Goldbach comet.** `comet.py` computes unordered `r(n) = #{p <= q primes : p+q = n}` and the matching Hardy–Littlewood main term.
3. **Ordered factorisations.** `buildability.py` computes `F(n)`, the number of ordered products of integers `>= 2` that equal `n`. `signature_formula.py` recomputes `F` from the exponent signature.
4. **GUE spacing probe.** `gue.py` and `gue_note_01.py`–`gue_note_03.py` study nearest-neighbour spacings of local minima of the Goldbach residual after arithmetic-comb cleaning.

## Commands

```bash
python -m pytest tests/test_core.py -q
python counting_game/verify_coverage.py --bound 100000000
python counting_game/game.py --limit 200
python comet.py 100000
python residuals.py 100000
python signature_formula.py
python buildability.py --limit 100000
python residual_cross.py --limit 100000
```

The locked GUE notes default to `N = 10^7` and were not re-run at that size in this review. A reduced smoke run is:

```bash
python gue_note_03.py --N 200000 --surrogates 8 --bootstrap 20 --zeta 20 --primorial 2310
```

## Observed results (this machine)

**Tests.** `13 passed`.

**Coverage at `N = 10^8`.** 5,761,448 primes in `[19, 10^8]`. Joint failures of `R_A` and `R_B`: 0. `R_A` holds for 440,309 primes (7.642%). `R_B` holds for every tested prime. `M_min` supremum = 1039 at prime 37,998,941. Runtime: sieve 3.8s, verify 5.2s.

These counts match the repository's previously reported `10^8` table: 440,309 twin-upper primes and 5,321,139 remaining primes.

**Sandbox at `limit = 200`.** Axiomatic value `{11}`; unique prime with `min_arity >= 4` is 17, witness `2+3+5+7`. Union of builders and axiomatic values equals the primes up to 200.

**Goldbach counts.** FFT and naive unordered `r(n)` agree. Sample values: `r(4)=1`, `r(10)=2`, `r(100)=6`. No even `n` in `[4, 10^5]` has `r(n)=0`. After matching the Hardy–Littlewood constant to the unordered count, mean `r(n)/HL(n)` for even `n` in `[1000, N]` is 1.231 at `N=10^5`, 1.188 at `N=10^6`, and 1.165 at `N=5·10^6`.

**Ordered factorisations.** `F(12)=F(18)=8`, `F(8)=4`, `F(24)=20`, `F(48)=48`. The signature formula matches the sieve for all `n <= 10^5` (159 signatures). Direct enumeration gives

- `P_2(k) = (k^2 + 7k + 8)/2`
- `P_3(k) = (k^3 + 15k^2 + 56k + 48)/6`
- `P_4(k) = (k^4 + 26k^3 + 203k^2 + 538k + 384)/24`

**Buildability / residuals at `N=10^5`.** 9,592 primes. `F` depends only on exponent signature. Pearson correlation of Goldbach and buildability residuals: `-0.028`.

## Review fixes that affect numbers

- `r(n)` is unordered; the old Hardy–Littlewood function used the ordered constant `2 C_2`, so `r/HL` concentrated near `0.6` rather than near `1`.
- The published `P_2`, `P_3`, and `P_4` polynomials did not match `F(p^k q^j)`. The note and verification prompt now use the values computed from `F`.

## Not checked here

- Full locked GUE protocol at `N = 10^7` (Notes 01–03).
- Novelty of `m_d<` or of the `P_j` / `Q_m` families.
- Rebuilding the committed PDFs after the TeX polynomial correction.
- FFT Goldbach counts beyond the tested range; at very large `N`, float64 convolution can lose integer precision.
