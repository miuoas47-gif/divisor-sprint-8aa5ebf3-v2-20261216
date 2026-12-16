# divisor-sprint-8aa5ebf3-v2-20261216

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/miuoas47-gif/divisor-sprint-8aa5ebf3-v2-20261216/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/miuoas47-gif/divisor-sprint-8aa5ebf3-v2-20261216/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Exact sum-of-divisors sigma(X) for up to 128 integers below 2^62, as
fast as Python allows: trial division by the primes up to 100,
deterministic Miller-Rabin for below 2^64 (so strong pseudoprimes and
Carmichael numbers are judged correctly), perfect-square and cube
extraction by integer roots, a short Fermat difference-of-squares
probe for close factor pairs, and Pollard's rho in Brent's form with
batched gcds and fresh constants on failure for the hard semiprimes.
Duplicate inputs are answered from a cache, and sigma is built in
exact integer arithmetic however large it grows.

## Run it

```sh
python3 -P -s main.py
```

The program reads the only `<id>.in` file in `/input` (or
`$MAKEFUN_INPUT_DIR`): a count N followed by N integers, one per line.
It writes one sigma value per line to `/output/<id>.out` (or
`$MAKEFUN_OUTPUT_DIR/<id>.out`).

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>
