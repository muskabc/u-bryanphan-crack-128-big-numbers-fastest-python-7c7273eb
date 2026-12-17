# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/muskabc/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/muskabc/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Factors up to 128 integers below 2^62 into sorted prime factors.

Approach (`main.py`, Python 3.13 standard library only):

- Strip factors of two by trailing-zero count and small odd prime
  factors (up to 997): one gcd against a primorial, computed in C,
  decides whether trial division in each range can succeed at all,
  so prime inputs skip the division loop entirely.  Anything left
  below 1009^2 after that is prime outright.
- Deterministic Miller-Rabin primality: size-adaptive proven base
  sets, ending with the seven bases that decide every integer
  below 2^64, so strong pseudoprimes and Carmichael numbers are
  handled correctly.
- Pollard's rho with Brent's cycle search, gcds batched every
  64 steps and inner loops unrolled eight steps at a time, to split
  the remaining composites, with a per-number polynomial choice
  and a restart if a polynomial degenerates.
- Perfect-square and perfect-cube shortcuts, and a cache so a
  repeated input value is factored only once.

Reads the single `.in` file from `MAKEFUN_INPUT_DIR` (default
`/input`) and writes the matching `.out` file to
`MAKEFUN_OUTPUT_DIR` (default `/output`), one line of
space-separated prime factors per input number.

---

Built for [make.fun](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
