# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/wantakimax6/crack-128-big-numbers/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/wantakimax6/crack-128-big-numbers/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![repo](https://img.shields.io/badge/repo-wantakimax6%2Fcrack--128--big--numbers-blue)](https://github.com/wantakimax6/crack-128-big-numbers)
[![license](https://img.shields.io/badge/license-MIT-green)](LICENSE)

Entry for the make.fun bounty
[Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb):
factor up to 128 integers, each between 2 and 2^62 − 1, into primes in
non-decreasing order — least CPU time wins, every hidden test capped at
0.75 seconds including Python's start.

`main.py` reads the single case from `/input/<id>.in` and writes the
answers to `/output/<id>.out`. With no `/input` directory it falls back
to stdin → stdout, so the public sample works locally:

```text
$ printf '3\n360\n999999937\n1000000016000000063\n' | python3 main.py
2 2 2 3 3 5
999999937
1000000007 1000000009
```

## How it is fast

The pipeline spends the cheap C-implemented operations first and only
falls back to a Python-level loop for genuinely hard residuals:

1. **Primorial gcd instead of trial division.** One `gcd` against the
   product of all primes up to 997 reveals every small factor at once.
   The distinct primes are read off by trial-dividing the (tiny) gcd
   itself, stopping at its square root — this replaces 168
   Python-level divisions per number with a single C call.
2. **Perfect-square check** via `math.isqrt`, so prime squares never
   pay for a primality test or a rho run.
3. **Deterministic Miller–Rabin with size tiers.** Bases (61, 7, 2)
   decide below 4,759,123,141; (11, 7, 5, 3, 2) decide below
   2,152,302,898,747; above that the seven bases
   (325, 9375, 28178, 450775, 9780504, 1795265022, 2) decide every
   number below 2^64. Bases are ordered so strong pseudoprimes to
   small bases fail on the first base tried, and a base that the
   candidate itself divides is skipped.
4. **Three more primorial gcds** for composite residuals, covering the
   primes 1009–7993 in doubling ranges. A gcd smaller than the square
   of its range start must be a single prime, so extraction is
   normally free.
5. **Pollard–Brent rho** for what remains: gcd every 256 steps, the
   difference product reduced modulo n only every fourth step, the
   advance loop unrolled four-wide, no `abs()` in the hot loop. Both
   halves of every split are rechecked (square, then Miller–Rabin)
   before being accepted as prime.

Repeated inputs are factored once (results are cached), parsing is a
single `bytes.split()`, and the only imports are `math.gcd`,
`math.isqrt` and `os.listdir`.

## Verification

- All four public kit examples (`ex1-brief`, `ex2-edges`,
  `p1-practice`, `p2-full`) reproduce the reference output byte for
  byte.
- 313 constructed cases pass: edges (2, 3, 4, 2^62 − 1, 2^62 − 2,
  2^61 − 1, 2^62 − 57, 2^61, 3^39), strong pseudoprimes (2047,
  3215031751, 3825123056546413051), Carmichael numbers (561, 1105,
  1729), prime squares and cubes, smooth numbers, products of two to
  four large primes, and primes that divide a Miller–Rabin base
  (14089, 18031).
- Against a reference implementation built exactly as the kit
  describes (trial division by primes below 1000, seven-base
  Miller–Rabin, Brent rho with a gcd every 128 steps), this entry was
  faster on every public example in local timing — about 15% less
  total in-process time across the four examples (161 ms vs 190 ms).
- A synthetic hardest-case batch (5 semiprimes with both factors above
  2^28, 11 with both above 2^24, 112 mixed primes/uniform/smooth
  numbers) factored in about 125 ms in-process, about 155 ms as a
  fresh `python3 -P -s main.py` process — well inside the 0.75 s cap.

## License

MIT — see [LICENSE](LICENSE).
