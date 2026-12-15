# Crack 128 Big Numbers — Fastest Python Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Arif201501/crack128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Arif201501/crack128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Bounty page: https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb

Entry for the make.fun bounty
`u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb`
(free entry, $2 pool across the top 3, deadline 19 Dec 2026 01:00 UTC).

`main.py` (Python 3.13, standard library only) reads `/input/<id>.in` —
line 1 is N (1..128), then N integers X with 2 <= X < 2^62 — and writes
to `/output/<id>.out` one line per X: its prime factors in
non-decreasing order, repeated with multiplicity, single-space
separated. With no `/input/*.in` present it falls back to stdin/stdout
so the brief's public sample check works as written.

## Method

CPython rewards C-implemented `gcd`/`pow` over Python-level loops, so
the solver is built around them:

1. **Primorial-gcd screening** — every prime below 1000, grouped into
   24 chunks whose products fit in 62 bits; one `gcd` per chunk strips
   all small factors (with multiplicity) at C speed.
2. **Deterministic Miller-Rabin for < 2^64** — Sinclair's 7 bases,
   with smaller proven base sets below 4.76e9 (2, 7, 61) and 1.16e12
   (2, 3, 5, 7, 11). Strong pseudoprimes and Carmichael numbers are
   judged composite, never prime.
3. **Perfect-square split** via `isqrt`, so prime squares never reach
   rho.
4. **Pollard-Brent rho** — batch gcd every 128 steps, batch product
   reset per batch, deterministic start (y=2, c=1, retry c+1) so two
   runs write identical bytes.
5. Duplicate inputs are factored once (cache).

Variants measured and rejected on a simulated hidden-test mix:
screening bounds 47/100/200/500/2000/4000 (1000 won), batch-product
accumulation without per-step mod, `math.prod` batching, unrolled
inner loops, and a Pollard p-1 stage via `pow` (a random prime factor
near 2^31 has a 100-smooth p-1 with probability ~0.5%, so the stage
costs more than it saves).

## Tests

`python3 test_main.py` checks the solver against an independent oracle
(trial division below 100000 + Miller-Rabin to the first 12 primes +
Floyd rho) on edge cases (2, 3, 4, 2^62-1, 2^62-57, 2^61-1, 2^61,
3^39, prime squares, 2047, 3215031751, 3825123056546413051, Carmichael
numbers), every integer 2..4999, and 420 randomized cases, plus the
brief's sample byte-for-byte, duplicates, the stdin fallback, and a
timed 128-number batch with five hard ~2^31-factor semiprimes.

## License

MIT (see LICENSE).
