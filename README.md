# Divisor Sum Sprint: Fastest Python

![make.fun](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg) ![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/pasukangaming/divisor-sum-sprint-20261216/rank.svg) ![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/pasukangaming/divisor-sum-sprint-20261216/reward.svg)

Entry for the make.fun competition
[Divisor Sum Sprint: Fastest Python](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3):
print the sum of all positive divisors of each of up to 128 integers
below 2^62, as fast as possible in Python 3.13.

`main.py` reads the case from `/input/<id>.in` (or
`$MAKEFUN_INPUT_DIR`) and writes one exact divisor sum per line to
`/output/<id>.out` (or `$MAKEFUN_OUTPUT_DIR`).

## Approach

- **Small factors:** one gcd against the primorial of the primes below
  1000 tells whether a number has any small prime factor; trial
  division only runs when it does.
- **Primality:** deterministic Miller–Rabin with the smallest known
  base set for the number's size, and Jim Sinclair's seven bases
  (valid below 2^64) for large numbers — strong pseudoprimes and
  Carmichael numbers are rejected correctly.
- **Squares and close primes:** perfect squares split through
  `isqrt`; a few Fermat steps catch products of two very close primes.
- **Hard composites:** Pollard's rho in Brent's form, with several
  composite cores iterated *packed together* modulo their product, so
  one Python loop step advances every core's rho sequence at once.
  Batch gcds reveal which cores split; a polynomial that closes
  without a factor is retried alone with a different constant.
- Duplicate inputs and repeated sub-cores are cached, and sigma is
  accumulated multiplicatively from prime exponents, exact at any size.

## License

MIT — see [LICENSE](LICENSE).
