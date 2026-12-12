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

## Checks for Sections 13–19

[The additional tests](tests/test_solids.py) run under the same test command. [The phase comparison](src/twins.py) is also runnable with `python -m src.twins`. It computes the discrete transverse spectra in Sections 15.1 and 15.5 and prints the phase factors visible at the next order.

| Result | Main issue checked |
|---|---|
| [Countable sets](docs/13-volume.md#thm-volume-countable) | A regular Hilbert subdivision cannot absorb every perturbation. Enlarged squares supply margins, and recursively filling the gaps is used for absolute continuity of the whole law. The test checks the first 100 level budgets with rational arithmetic. |
| [Solid responses](docs/14-interior.md#thm-solid) | Conditioning on all clock readings requires preserving even the later readings. The clock direction has a nonzero third component so a second-order equation on the lifted time interval preserves that projection everywhere. The test checks the initial jet. |
| [Equal spectra](docs/15-twins.md#thm-dense-code) | Discrete tests check coverage of all Hilbert cells, equality of spectral matrices, higher-order phase ratios, the inverse jet and the core Jacobian. Every finite polygon is still one-dimensional. The countable theorem uses an infinite construction and complete lag functions. |
| [Two tones](docs/16-two-tones.md#thm-two-tones) | Numerical checks repeat the cone, the common metric, its two null directions, the occupation bound, transfer residues and the contraction estimate. The scalar reduction and rectifiability arguments are analytic. |
| [Knots](docs/17-knots.md#thm-knot-program) | The tests include the frame determinant for a round core. In the proof the transverse derivative becomes small under detuning, while the other derivative retains a forcing term. Its support is essential for controlling a tube. There is no computed mode budget for an arbitrary knot. |
| [Collapse](docs/18-rigidity.md#thm-curve) | The proof treats zero velocity separately from moving phase charts. The topological obstruction concerns a continuous stationary map. It makes no claim about arbitrary discontinuous invariant sets. |
| [Joint continuity at equality](docs/19-critical.md#thm-joint-critical) | The logarithmic allowance pays for growing moments and parameter nets. The test checks the prescribed free-digit counts on a finite range. A regular set of positive critical Hausdorff measure is outside this proof. |

The Gaussian constructions prove existence. The computer checks neither choose the infinite random realization nor certify any limiting dimension. All new chapters are research drafts.

## Checks for Sections 20–25

Run `make check` for the whole suite. Run `python -m src.prediction` for the two columns of root limits in Section 25. [The implementation](src/prediction.py) also provides the linear weights in order from oldest reading to newest. Polynomial division in floating point is suitable for moderate orders. Its accuracy can deteriorate with order, step and measurement noise.

| Argument reviewed | Finite cross-check or scope |
|---|---|
| [Velocity](docs/20-velocity.md#thm-velocity-lags) | Check the terminating decimal cancellation and the surviving phase of a repeating decimal. The graph-to-image step for the three specified coordinates needs the projection argument (20.8). |
| [Delay laws](docs/21-delays.md#thm-delays) | Check the frequency multiplier and exact worst-case noise gain of the binomial rule. The probability-one construction controls an uncountable set of time patterns via nets. Fourier weights in the phase variables give the full-dimensional fibers. |
| [Memory](docs/22-memory.md#thm-memory) | Compare moment coordinates and transfer coefficients. The proof uses the compactness of bounded sensor sets in the weak topology after retaining one nonzero coordinate. It does not assert a density on Hilbert space. |
| [Finite records](docs/23-records.md#thm-records) | Numerically integrate the three truncated scalar convolutions for two test ratios. Compare their recombination with the full resolvent and translation factors. Support localization of the prepared state is essential. |
| [Packing criterion](docs/24-criterion.md#thm-criterion) | Check the last possible polynomial identity for rank by rational arithmetic. The necessity proof uses a submeasure of positive mass. The sufficiency proof uses deterministic ratio nets of bounded variation before taking expectations. |
| [Prediction](docs/25-prediction.md#thm-prediction) | Compare both rate formulas to cosine extrema, the block mesh to its inverse-square scale, and the residuals through degree 12 to their polynomial bounds at several horizons. The lower bound needs the entropy estimate for the modified amplitudes of (25.1). |

[Tests of observation identities](tests/test_readings.py) · [Prediction tests](tests/test_prediction.py)
