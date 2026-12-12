# Verification notes

The [article](docs/README.md) contains the arguments. These notes identify the steps most likely to go wrong. The tests exercise finite consequences and arithmetic. They cannot establish infinite-dimensional probability statements or limits of covering exponents.

## Mathematical checks

| Step | Check performed |
|---|---|
| [Central branch, §1](docs/01-system.md) | Recomputed the characteristic polynomial and the three leading minors of the Lyapunov inequality with rational arithmetic. The norm bound follows from a positive quadratic form, so diagonalizability alone is never used to bound the Euclidean operator norm. |
| [Cantor addresses, §2.1](docs/02-cantor.md) | Check that digit tails cannot cancel a first difference, that the rational approximation contradicts the quadratic norm estimate, and that fixing the square positions costs only a sublinear number of bits. Interpolation can decrease across a gap. |
| [Arc, §2.2](docs/02-cantor.md) | Both first-level triangles lie in the parent and their cones at the common endpoint have a positive angle. Separation after filling gaps is used only for pairs in the residual closed set. |
| [Profile, §2.3](docs/02-cantor.md) | The cubic factor has derivative bounded by **13** on the full support. The endpoint value at s = 2 and real arc coordinate 1 rules out 12. The corrected bound lies well within the stated margin. |
| [Recurrence, §2.4](docs/02-cantor.md) | Excluded returns through all six copies up to time 10,000. The tail has to be small in the fiber metric. Merely bounding its amplitude would leave a gap at arbitrarily small scales. |
| [Smoothing, §2.5](docs/02-cantor.md) | Integration by parts is localized near the rough set. The reciprocal of the speed difference is used only where it is bounded. The alternating copies leave a single contributing pair in the rank certificate. |
| [Exceptional directions, §3](docs/03-bound.md) | Kept Hausdorff and packing claims separate. The first uses infinitely many high-energy bands. The second uses a lower covering bound at every sufficiently small scale. At the endpoint positive lower content forces a countable exceptional set. |
| [Simultaneity, §4](docs/04-random.md) | The interpolation lemma isolates several pairs even if they reuse the same random coefficients. A high moment controls a deterministic net of slopes. The probability-one intersection is countable. No uncountable intersection of pointwise probability-one events is taken. |
| [Compact sets, §4.4](docs/04-random.md) | Independent packets can be conditioned on. The extra denominator prevents smaller pieces from exceeding the target dimension. Every sufficiently fine countable cover contains a piece through each given point. |
| [Detuning, §5](docs/05-crossover.md) | The lower bound uses separated product blocks and a two-dimensional intermediate value theorem. Closeness in Hausdorff distance by itself would only control coarse scales. Bounded partial quotients are required for the uniform time comparison. |
| [Published examples, §6](docs/06-audit.md) | The impulse responses to channels two and three are nonnegative in the first coordinate, giving confinement for the complete solution and for zero initial state. Fourier support gives a summable derivative series and a nonzero rank minor. The decaying transient costs at most order log(1/epsilon)/epsilon additional boxes. |

## Executable checks

Run `make check` at the repository root. The tests use Python 3.10+ and NumPy.

- [Exact arithmetic](tests/test_certificates.py) covers the minors, transfer polynomials, recurrence cutoff, tail error and key geometric margins.
- [Explicit profile](tests/test_geometry.py) covers exact rational addresses, the arc, cutoff derivatives, recovery of the local state and inversion of the six torus charts.
- [Random Fourier prefixes](tests/test_series.py) covers exact resonant index sets, transfer vectors, reproducibility, coincident labels, confinement and the response equation.
- [Interpolation](tests/test_interpolation.py) checks the complex polynomial construction on three pairs sharing one family, including a purely transverse difference. It exercises both branches of Lemma 4.2.
- [Example 3](tests/test_audit.py) checks the phase equation independently by spectral differentiation, high-mode alias handling, direct box enumeration and the full reference table.

The finite model has three distinct sources of error. The analytical Fourier-tail bound in §6 does not bound roundoff, grid sampling or regression error. In §2 the global evaluator returns a binary64 approximation to the forcing. The function `target_state` returns the designed local contribution and omits the remote past and the small background. In §4 mode selection uses integer bits, while evaluation still uses floating-point arithmetic. The number of terms grows exponentially with level, so start with levels 8–12.

The base-eight example implemented in [src/series.py](src/series.py) uses a uniform amplitude of 1/16. Its full coefficient sum is bounded absolutely for every continuation with coefficients in the design square. The resulting bound on the first coordinate is below 0.323. The almost sure Hölder and lower dimension conclusions require the infinite probability model. The program does not certify a particular seed.

Run `make figure` with Matplotlib installed to regenerate [the illustration](figures/spectrum.png). The website renders the [seven chapters](docs/README.md) from Markdown in this repository.

## Checks for Sections 8–12

| Result | What was checked |
|---|---|
| [Mixed scales](docs/08-compact.md) | [Tree tests](tests/test_profile.py) compare cover and mass bounds, including exhaustive occupancy patterns on eight leaves. The proof handles the high bands by transverse 2-variation. The exact equality test uses one array across all slopes and takes its subsequential limit before fixing a slope or resolution. |
| [One spectrum](docs/09-spectrum.md) | [Digit tests](tests/test_spectrum.py) check prefix feasibility, extreme values and dual binary expansions. The proof includes all threshold levels by countable approximation. Dimensions along the real line refer to the full phase image at rational parameters. |
| [Computable choices](docs/10-explicit.md) | Conditional means use unconditional normalizing denominators. A tail after conditioning costs at most the reciprocal of the cylinder probability times the unconditional tail. The selection rule is a proof of computability. The repository computes the slope coding and finite prefixes. It does not evaluate the high-dimensional integrals of the infinite selection procedure. |
| [Switching](docs/11-switching.md) | [Exact arithmetic](tests/test_switching.py) checks the linear inverse, derivatives, time budget, crossing margins, local rank patch and fiber estimates. The threshold is sufficient only. Adding such an overshoot to 1 in binary64 would erase it. |
| [Observation](docs/12-observation.md) | [Scale and grid checks](tests/test_observation.py) cover the crossover, detuning estimates and convergent strips. The uniform lower bound loses a subpower factor. No finite data series certifies the exponent. |

[Additional exact checks](tests/test_extensions.py) compare the closed formula on binary digit sets against the tree recursion and verify the transfer polynomial, the two nonzero seeded coefficients and the level-ten tail bounds.

The initial seven sections also have an earlier typeset source in the repository. The Markdown chapters are the maintained article. The switching input, the sharp spectrum input and the regularly spaced Cantor example with the time law are distinct constructions.
