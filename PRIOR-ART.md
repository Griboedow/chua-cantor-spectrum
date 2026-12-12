# What may be new

Comparison dated 12 December 2026. This is a targeted search of accessible literature, including arXiv full-text search, author pages, journal records and citation trails. It is not a priority certificate. Some comparisons below rely on abstracts. An equivalent result expressed in the language of transport equations, directional integration or irregular invariant graphs could still have been missed.

## Claims evaluated

| Candidate result in this manuscript | Closest overlap found | What remains distinctive in the comparison |
|---|---|---|
| Exact dimension two in the 2019 examples, §6 | The original authors already gave an upper bound and numerical estimates | A positive-kernel confinement proof and a differentiability and rank calculation for the actual inputs |
| One exceptional ratio and a two-scale covering law, §5 | Frequency changes affecting dimension have a substantial history | A uniform two-sided estimate in both detuning and resolution for a fixed scalar drive, with a matching observation time for bounded partial quotients |
| An explicit Cantor set of maximal slopes, §2 | Self-similar arcs and digit coding are standard tools | The one-channel realization and the control of increments from earlier returns on every fiber |
| Exact criterion for compact maximal sets, §§3–4 | Fourier estimates for exceptional directions, random dimension distortion and variation embeddings all have precedents | Necessity and sufficiency of zero packing dimension within this restricted family of responses |
| Optimal common dimension for regular compact sets, §§3–4 | Generic projection theorems and sharp random constructions for exceptional families | Prescribing the set, achieving equality at every member with a single input, and proving dimension two outside it |

The last two claims seem the strongest candidates for an original contribution. I found no direct match for their combination of hypotheses and conclusions. I would not claim a first example of a dimension jump, a first connection between arithmetic and dimension, or a new general principle about projection regularity.

## Sources and scope

1. [Anikushin, Reitmann and Romanov (2019)](https://www.researchgate.net/publication/334107997_Analytical_and_Numerical_Estimates_of_the_Fractal_Dimension_of_Forced_Quasiperiodic_Oscillations_in_Control_Systems). The model is equation (19), the series is (32) and the upper bound is (33). Compared §§5.1 and 5.3, especially Figure 7. A fit close to an upper bound is compatible with a strictly smaller limiting dimension. We leave the analytical upper bound intact.
2. [Kuznetsov and Reitmann, chapter 4 (2020)](https://doi.org/10.1007/978-3-030-50987-3_4). The accessible chapter description places the Chua application in §4.8. The full chapter was unavailable for comparison. This is a particular limitation for assessing priority of the calculation in §6.
3. [Naito (1996)](https://doi.org/10.1017/S014338570000910X), [Rynne (1998)](https://doi.org/10.1017/S0143385798120886) and [Anikushin (2019)](https://doi.org/10.1134/S1063454119030038). Relevant background on dimension estimates, Hölder regularity, almost periods and Diophantine approximation. Compared the Cambridge records and the accessible Anikushin manuscript.
4. [Naito, Lower Estimates of Dimensions for Quasi Periodic Orbits (1998)](https://repository.kulib.kyoto-u.ac.jp/items/0065205b-eece-488a-afaf-5edbaedfe72c). See Theorems 3 and 4 and especially Remark 5. The example uses an evolution equation in Hilbert space and a parameter in a Weierstrass-type signal. Arbitrarily small parameter changes can already have dramatic consequences there. Our forcing lives on a fixed two-torus and our phase image is in three dimensions.
5. [Peres and Schlag (2000), Proposition 6.1](https://doi.org/10.1215/S0012-7094-00-10222-0). A closely related Fourier-energy mechanism bounds the exceptional set for Sobolev regularity of orthogonal projections. Our bands involve the resolvent evaluated at a linear form in the slope, followed by a covering estimate for a response image.
6. [Friz and Victoir, Theorem 2](https://arxiv.org/abs/math/0511520). We use their fractional Sobolev to variation embedding in §3 and give the short partition argument needed here. This is an existing ingredient.
7. [Balogh, Monti and Tyson (2013), Theorem 1.4](https://doi.org/10.1016/j.matpur.2012.06.005). A random Sobolev map attains a lower dimension bound for almost every selected parallel subspace in the specified Hausdorff measure. [Balogh, Tyson and Wildrick](https://arxiv.org/abs/1601.07205) also construct simultaneous dimension distortion on a large family of parallel lines by a quasiconformal map. The quantifier “simultaneously” alone is not a novelty claim.
8. [Ciccotti and Mulargia (2002)](https://doi.org/10.1103/PhysRevE.65.037201) and [Jorba and Tatjer (2008)](https://doi.org/10.3934/dcdsb.2008.10.537). Finite-scale inference and the appearance of fractal geometry in smooth objects have precedents. The specific comparison in our §6 is a direct steady-state calculation for the cited forcing.

## Search trail

The main terms included “fractal dimension of quasi-periodic orbits”, “forced quasi-periodic oscillations”, “Chua”, “frequency ratio”, “prescribed exceptional directions”, “Sobolev dimension distortion”, “Hölder forcing”, “Cantor”, “simultaneous” and related queries in Russian including the names Anikushin, Reitmann and Chua. The search also covered related work on projections and fractional regularity. Much of the material returned under “Cantor spectrum” concerns spectral gaps of quasiperiodic operators, a different observable.

A meaningful challenge to the claimed contribution would be a prior theorem that specializes to a fixed scalar input passed through this family of stable resolvents, prescribing the dimension for **each** slope in a compact set and controlling the complement. A result for almost every parameter does not give that conclusion simply by changing quantifiers.

<a id="extensions"></a>

## Relation of the extensions to prior work

The mixed-scale covering cost in [Section 8](docs/08-compact.md) is a dyadic version of an established dimension profile. See K. J. Falconer, [A capacity approach to box and packing dimensions of projections of sets and exceptional directions](https://doi.org/10.4171/JFG/96), *Journal of Fractal Geometry* 8 (2021), 1–26, and the earlier [projection theorem of Falconer and Howroyd](https://doi.org/10.1017/S0305004100074168). Section 8 gives the kernel comparison directly, so the normalization of the covering cost is explicit.

The mathematical question here concerns a family of stable response operators with a shared input. The mixed-scale argument gives matching bounds for the worst slope, including a construction in that restricted class. The separate table criterion uses finite linear programming and compactness. Its generality comes at the cost of a limit and a search over covers.

The [simultaneous sharp spectrum](docs/09-spectrum.md#thm-full-spectrum), [choice of coefficients](docs/10-explicit.md#thm-computable), [switching example](docs/11-switching.md#thm-switching) and [time estimates](docs/12-observation.md#thm-cantor-time) are additional derivations. The comparison above does not establish priority for these extensions. The conditional expectation method, compactness arguments, fixed point estimates and continued-fraction tools have independent histories.

## Solid images, phase information and knot types

The comparison for Sections 13–19 concerns specific constructions and quantifiers. Each method below has a substantial history.

| Related work | Relation to the present proofs |
|---|---|
| [Antunović, Peres and Vermesi](https://arxiv.org/abs/1003.0228) and [Shieh and Xiao](https://doi.org/10.4064/sm176-1-3) | Robust space filling under perturbations and interiors via continuous occupation densities are known ideas. [Section 13](docs/13-volume.md) uses shrinking overlaps at the exact exponent one half. [Sections 14](docs/14-interior.md) and [19](docs/19-critical.md) use correlated output coordinates of one scalar drive, with one realization for every slope on a prescribed set. |
| [Prichard and Theiler](https://doi.org/10.1103/PhysRevLett.73.951) and [Kakarala](https://arxiv.org/abs/0902.0196) | Fourier phase changes can keep multichannel correlation data intact. The bispectrum can recover phase under suitable support assumptions. [Section 15](docs/15-twins.md) exploits gaps in the support and ties them to an exact choice of geometric outcomes at each listed ratio. |
| [Anikushin](https://doi.org/10.20537/nd190110) and [Fuhrmann](https://arxiv.org/abs/1512.08763) | Smith reduction for almost periodic forcing and the possibility of strange nonchaotic dynamics are established themes. [Section 16](docs/16-two-tones.md) uses the coefficients of this circuit to obtain one scalar fiber variable, dimension preservation under physical projection and bounds on the central occupation fraction. |
| [Birman and Wrinkle](https://arxiv.org/abs/math/9810026) following Vassiliev, and [Spears and Szeri](https://doi.org/10.1063/1.2005167) | All tame knots have holonomic representatives. Knotted tori and sequences of topological torus bifurcations have also been studied in a quasiperiodic Mathieu equation. The assertion in [Section 17](docs/17-knots.md) is a prescribed finite list of ambient knot types selected by one frequency in a single fixed scalar forcing, including a variant with solid responses on a Cantor set. No transition scenario between the windows is assumed. |

The search covered local times and interior points of Gaussian images, space-filling paths with drift, multivariate phase surrogates, bispectral reconstruction, quasiperiodic Chua reductions, holonomic braids and knotted tori. These comparisons do not establish priority. A specialist review would be particularly valuable for the critical simultaneous density estimate, the switching reduction and the common-mean construction for prescribed knots.

## Delay laws, memory and prediction

These comparisons concern Sections 20–25. The search included the original circuit paper, Weierstrass graph dimensions, continuous delay embeddings, finite-dimensional laws of almost periodic signals, dimension estimates from records, and linear and nonlinear prediction with a spectral gap. A search can miss results described in other terminology, particularly in harmonic analysis and stationary process theory.

| Result | Earlier work and scope of the comparison |
|---|---|
| [A change of dimension at rational velocity delays](docs/20-velocity.md#cor-three-velocity) | [Shen](https://arxiv.org/abs/1505.03986) and [Ren and Shen](https://arxiv.org/abs/2404.06778) provide the graph dimension results. The circuit calculation reduces individual sensors to these graphs and distinguishes terminating from nonterminating decimal shifts. It leaves the Lebesgue-typical irrational shift unresolved. The original paper's state-only estimate is a different measurement. |
| [Smooth delay laws and full-dimensional fibers](docs/21-delays.md#thm-delay-distributions) | [Gutman](https://arxiv.org/abs/1510.05843) gives a generic continuous delay embedding under periodic-point restrictions. Here a specially chosen profile is analytic in time but rough across the two-clock flow. A bounded frequency band alone would not single out the result. The frequency module has rank two and a single realization handles all independent finite families of compactly supported linear measurements. |
| [An infinite-dimensional torus](docs/22-memory.md#thm-memory) | [Naito](https://www.kurims.kyoto-u.ac.jp/~kyodo/kokyuroku/contents/pdf/1031-12.pdf) discusses striking dimension changes in almost periodic dynamics. [Kudryashova and Reitmann](https://doi.org/10.3934/jcd.2022020) study contraction for Volterra systems. The memory bank here has a direct diagonal contraction proof. The issue is the geometry of its projected laws for every surjective bounded observation, at several times if desired. |
| [Exact ambiguity of continuous records](docs/23-records.md#thm-records) | [Eckmann and Ruelle](https://doi.org/10.1016/0167-2789(92)90023-G) study limitations on estimating dimensions from samples. Here even the drives and the prepared steady states coincide on whole finite intervals. The alternative profile is allowed to depend on those intervals. |
| [Packing criterion](docs/24-criterion.md#thm-criterion) | The countable-cover description of packing dimension and the resolvent estimates in Sections 3 and 4 are the starting points. Here arbitrary observation times, an absolutely continuous component of possibly small mass, and the law of an entire trace in a function space lead to the same zero-dimensional threshold for compact irrational sets. The statement about a trace concerns the dimension of its law. |
| [Optimal prediction](docs/25-prediction.md#thm-prediction) | The arc-capacity formula is familiar from linear prediction, including [Babayan and Ginovyan, Theorem 5.3](https://arxiv.org/abs/2210.06603). Conditional entropy bounds for arbitrary prediction rules appear in [Fang et al., Theorem 2](https://arxiv.org/abs/1904.04765). Our candidate contribution is the matching entropy estimate and sharp rate against arbitrary Borel rules for a fixed two-angle signal with pure point spectrum, at every sampling step and even at sublinear forecast horizons. |

The last comparison does not imply that atomic spectra always lead to this rate. Even a finite collection of frequency lines can admit an exact finite recurrence. No priority claim or external peer review is implied.
