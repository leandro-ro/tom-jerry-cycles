# Tom/Jerry elliptic-curve cycles

This repository constructs Jerry-256 and Jerry-384 as prime-order cycle partners for the fixed Tom curves from ZKAttest. Each Jerry curve has equation `y² = x³ − 3x + b` over `F_p` and group order `q`. Its Tom partner is defined over `F_q` and has group order `p`. The two Jerry curves use the NIST P-256 and P-384 **base-field primes**, respectively. Their group orders and curve parameters are given below.

The [CATD implementation](https://github.com/leandro-ro/catd-folding) uses both Tom/Jerry cycles.

## Jerry-256 parameters

| Parameter | Value |
| --- | --- |
| Field modulus `p` | `0xffffffff00000001000000000000000000000000ffffffffffffffffffffffff` |
| Prime group order `q` | `0xffffffff0000000100000000000000017e72b42b30e7317793135661b1c4b117` |
| Coefficient `a` | `-3` |
| Coefficient `b` | `0x2cdd09a8723361a77749f36302fe09a79ec56761e2e3edd12d14768f57a8e397` |
| Generator `G_x` | `0x3` |
| Generator `G_y` | `0x698e3fd821a7c568cacca91a44e6496f5c94348cca22df1cc838c72ee0bbc78a` |
| Cofactor | `1` |
| CM field discriminant | `-4155` |
| Simplified-SWU parameter `Z` | `-10` |

[Curve file](curves/tom256-partner-7) · [Construction and map vectors](verify-out/construction.json) · [Verification evidence](verify-out/tom256-partner-7/)

## Jerry-384 parameters

| Parameter | Value |
| --- | --- |
| Field modulus `p` | `0xfffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffeffffffff0000000000000000ffffffff` |
| Prime group order `q` | `0xfffffffffffffffffffffffffffffffffffffffffffffffeaf5f689f8669fb41b08d5f5edffd26599c434bbd978917c5` |
| Coefficient `a` | `-3` |
| Coefficient `b` | `0x209983aa08af2dc3e9e75eda4af7a13df422e5d3a567b233990a13beb40892559ea41f7d64948fe9df04ec985cfff506` |
| Generator `G_x` | `0x1` |
| Generator `G_y` | `0x5362d9d3d174eb4535abcbf8fb6be65713d681322656c1c24b8c310b0215e24d6fa85c664035e8b7dbd4743ab49f9eea` |
| Cofactor | `1` |
| CM field discriminant | `-619` |
| Simplified-SWU parameter `Z` | `-20` |

[Curve file](curves/tom384-partner-2) · [Construction and map vectors](verify-out/construction384.json) · [Verification evidence](verify-out/tom384-partner-2/)

## Construction and selection

Fix the Tom curve. Jerry’s required Frobenius trace is `t = p + 1 − q`, and Tom’s trace is `2 − t`. Both have the same Frobenius discriminant `t² − 4p = (2 − t)² − 4q = D f²`, where `D` is the CM field discriminant and `f` is the Frobenius conductor.

| Cycle | `D` | `f` | Maximal-order CM classes | Classes admitting `a = −3` | Selected / alternate root index |
| --- | ---: | ---: | ---: | ---: | --- |
| 256-bit | −4155 | 7019618127640898221939468283479924503 | 12 | 2 | 7 / 4 |
| 384-bit | −619 | 380201093441490505678902542719199835054253522446560116525 | 5 | 2 | 2 / 1 |

The generator uses Rubin–Silverberg Algorithm 3.9 for the class-invariant polynomial and Algorithm 3.1′ to choose the twist with order `q`. The zero-based root indices refer to its roots in `F_p`, sorted by least nonnegative representative. The generator verifies that the resulting distinct `j`-invariants are exactly the roots of the Hilbert class polynomial for `D`. For each curve it proves primality, checks nonsingularity, and finds a nonidentity point killed by the target prime order. Hasse’s interval contains only one multiple of that prime, which proves the exact group order.

For a candidate with coefficient `A`, an isomorphic model with `a = −3` exists when `−3/A` is a fourth power in `F_p`. Both Jerry fields have `p ≡ 3 (mod 4)`, so a square test suffices. Among the eligible **maximal-order** models, the smallest nonnegative `b` determines Jerry. The generator takes the least positive `x` that gives a point and the smaller nonnegative `y`. Every nonidentity point generates the prime-order group. [Shared SageMath construction](cm_cycles.sage)

**Tom-384 implementation detail.** Tom-256 has an isomorphic model with `a = −3`. For the published Tom-384 model, `−3/A` is a nonsquare in Tom’s own field `F_q`. Implementations using the published Tom-384 model must support a general coefficient `A` in the doubling formulas. Jerry-384 itself supports the optimized `a = −3` doubling formulas. [Tom-256](curves/tom256) · [Tom-384](curves/tom384)

The generator verifies the four simplified-SWU conditions and records map-to-curve vectors, including exceptional inputs. Jerry-256 uses `Z = −10`. For Jerry-384, that value fails the irreducibility condition and `Z = −20` satisfies all four. The vectors cover the field-element map only. [RFC 9380, §6.6.2](https://www.rfc-editor.org/rfc/rfc9380.html#section-6.6.2)

## Reproduce

Run from the repository root with SageMath 10.9.

```sh
sage tom256_cycles.sage
sage verify_safecurves.sage curves/tom256 curves/tom256-partner-4 curves/tom256-partner-7

sage tom384_cycles.sage
sage verify_safecurves.sage curves/tom384 curves/tom384-partner-1 curves/tom384-partner-2
```

Each generator first reproduces Rubin–Silverberg Example 6.2. It writes the Tom and partner parameters under `curves/` and the construction record under `verify-out/`. Each curve file uses `p` for its own field and `l` for its own group order. The independent checker writes the individual criterion results and Pocklington primality certificates under `verify-out/<curve>/`. Three supplied divisors shorten the 384-bit factorizations. The checker verifies divisibility and proves the primality of the factors it uses. [256-bit generator](tom256_cycles.sage) · [384-bit generator](tom384_cycles.sage) · [SafeCurves checker](verify_safecurves.sage)

## Security assessment

The exponents below are the reference checker’s base-2 logarithms of generic Pollard-rho work estimates. The twist column uses the largest prime divisor of the quadratic-twist order. The SafeCurves twist criterion also checks the twist embedding degree and the estimated cost of a combined curve/twist attack.

| Curve | Main-group rho | Twist rho | SafeCurves twist criterion |
| --- | ---: | ---: | --- |
| [Tom-256](verify-out/tom256/) | 127.8 | 78.3 | Fail |
| [Jerry-256](verify-out/tom256-partner-7/) | 127.8 | 125.1 | Pass |
| [Tom-384](verify-out/tom384/) | 191.8 | 118.8 | Pass |
| [Jerry-384](verify-out/tom384-partner-2/) | 191.8 | 183.3 | Pass |

**Twist security matters when accepting external points.** Tom-384 improves on Tom-256’s twist and clears the checker’s fixed 100-bit rho threshold, but its twist has a 238-bit largest prime factor. This gives about `2^118.8` generic work on the twist, well below the main group’s `2^191.8`. Jerry-384’s twist has cofactor `127 × 1049` and a 367-bit largest prime factor. Its twist rho exponent is 8.5 bits below its main-group exponent, compared with a 2.7-bit gap for Jerry-256. Validate incoming points against the intended curve before secret scalar multiplication and reject the identity where the protocol requires a nonidentity point.

All four main curves pass the prime-field, nonsingularity, base-point, generic-rho, and transfer checks. For Tom-384 and Jerry-384, each main group has maximal embedding degree, equal to its prime order minus one. [Tom-384 embedding degree](verify-out/tom384/verify-embeddingdegree) · [Jerry-384 embedding degree](verify-out/tom384-partner-2/verify-embeddingdegree)

All four curves fail the large-CM-discriminant, Montgomery-ladder, completeness, and Elligator-2 criteria. The fixed 384-bit cycle has a smaller absolute CM field discriminant than the 256-bit cycle (619 versus 4155). Both values fall below the checker’s `|D| > 2^100` requirement. Neither cycle meets the full SafeCurves profile. The generic work estimates give no lower bound against all attacks. The completeness criterion concerns the models tested by SafeCurves and leaves open the use of complete short-Weierstrass formulas. The checker accepts the supplied “somewhat rigid” generation category. The two eligible partners at each size share the same order, trace, and twist order. [SafeCurves criteria](https://safecurves.cr.yp.to/)

## Sources

- Armando Faz-Hernández, Watson Ladd, and Deepak Maram. *ZKAttest: Ring and Group Signatures for Existing ECDSA Keys*, Table 1, specifies the original Tom curves. The Standard Curve Database provides an independent transcription. [Paper](https://eprint.iacr.org/2021/1183) · [Tom-256](https://std.neuromancer.sk/other/Tom-256/) · [Tom-384](https://std.neuromancer.sk/other/Tom-384/)
- NIST SP 800-186 specifies the P-256 and P-384 base-field primes. [NIST publication](https://csrc.nist.gov/pubs/sp/800/186/final)
- Karl Rubin and Alice Silverberg. *Choosing the correct elliptic curve in the CM method*, Mathematics of Computation 79 (2010), 545–561. The construction follows Algorithms 3.1, 3.1′, and 3.9. [Paper](https://doi.org/10.1090/S0025-5718-09-02266-2) · [Authors’ reference code](https://www.math.uci.edu/~asilverb/bibliography/CMmethod.html)
- Éric Brier and Marc Joye. *Fast Point Multiplication on Elliptic Curves through Isogenies*, AAECC 2003, 43–50, gives background on the `a = −3` optimization. [Authors’ paper](https://marcjoye.github.io/papers/BJ03isog.pdf)
- Daniel J. Bernstein and Tanja Lange. *SafeCurves: choosing safe curves for elliptic-curve cryptography*. This repository adapts their reference checker. [Checker](https://safecurves.cr.yp.to/verify.html) · [Twist criterion](https://safecurves.cr.yp.to/twist.html)
- RFC 9380. *Hashing to Elliptic Curves*, §6.6.2 and Appendix H.2, gives the simplified-SWU map and parameter criteria. [RFC](https://www.rfc-editor.org/rfc/rfc9380.html#section-6.6.2)
