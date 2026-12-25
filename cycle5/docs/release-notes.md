# Sparse binary jets at −1 · v0.5.0

Cycle 5 studies primitive unmatched affine constructions for sparse binary jets at −1. The proof and result tables are available in [`cycle5/`](https://github.com/arlegotin/sparse-binary-jets/tree/v0.5.0/cycle5).

## Main results

- For a fixed productive unmatched direction with nonzero centered slope product, the number of primes `p ≤ X` admitting a word of degree at most `p^(1−δ)` is `X^(1−δ/2+o(1))` for fixed `0 < δ < 5/12`. The upper bound holds for every fixed unmatched direction for `0 < δ < 1`.
- At degree `p^(3/4)`, one such direction reaches `X^(7/8+o(1))` primes, a zero proportion of all primes.
- Through slope height 120, the complete classification finds 27 productive directions among 288 positive-product pairs. Height 42 is the first productive nonzero-product direction.
- Two independent searches through height 500 find the same seven lines with reciprocal leading cost at most 500. The minimum listed leading cost is `17935321/102035`, about 175.776.
- The height-42 seed adds two prime residue classes to the prior reciprocal catalogue. Its exact limiting square coverage rises from about 0.4220842% to 0.4363996% without a degree restriction.

The statements concern the specified affine families. They do not settle the unrestricted 22-versus-24 question or imply a universal construction.

## Verification

The standalone checker validates 288 positive-product directions, 1,981 zero-product directions, the seed, exact catalogue coverage and all 5,056 cost-search directions. The results manifest SHA-256 is `e5710edc37cec7ddf3d637f0981d1cc9bd59d44db06a0ca69da91f3cb972cdf6`.

```sh
python3 -B -m unittest discover -s cycle5/tests
python3 -I -B -O cycle5/verify.py cycle5/results/manifest.json --full
```

The analysis uses the named analytic theorems and their published hypotheses in the [source ledger](https://github.com/arlegotin/sparse-binary-jets/blob/v0.5.0/cycle5/docs/sources.md). The proofs have not received external mathematical review or formal verification. Historical priority remains undetermined.
