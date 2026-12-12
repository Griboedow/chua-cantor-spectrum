# Exceptional frequency ratios in the forced Chua system

Research draft · 12 December 2026

Two clocks drive one Chua circuit. Choose an ordinary torus, a trefoil tube and a figure-eight tube by turning only the second clock. The same signal also gives a solid closure on a Cantor set of ratios. In another experiment the geometry changes even though every entry of the lagged correlation matrix stays fixed.

* **One input, several knots and a solid.** Start with [Corollary 17.3](17-knots.md#cor-knot-solid), then read [the critical Cantor construction](19-critical.md#thm-joint-critical).
* **What spectra miss.** Compare [two signals](15-twins.md#thm-twin), then see how [third-order statistics can fail](15-twins.md#thm-dense-code) even with perfect measurements.
* **Two pure tones.** [The switching circuit](16-two-tones.md#thm-two-tones) has a necessary time window for a jump. [Two amplitude regimes](16-two-tones.md#thm-tone-regimes) admit a complete list of minimal sets.
* **All dimensions from 2 to 2.5.** A separate input realizes a continuum of sharp Cantor levels.

[See the spectrum](09-spectrum.md#thm-full-spectrum) · [Compare two Cantor sets](08-compact.md#two-compact-sets) · [Find the observation time](12-observation.md#thm-cantor-time)

## What can a voltmeter tell us?

* **In the original experiments** the closure of $(x(t),\dot y(t),\dot y(t+2\pi s))$ has dimension $7/3$ at $s=1/10$ and $5/2$ at $s=1/9$. [Why the decimal expansion matters](20-velocity.md#cor-three-velocity).
* **Known input, hidden phase.** With a specially chosen drive, the voltage is analytic in time. Every finite list of distinct samples has a smooth joint density. [Two angles survive every finite test](21-delays.md#thm-delay-distributions). For a variant, [the sharp prediction rate](25-prediction.md#thm-prediction) holds against all Borel rules.
* **Unknown input.** Even continuous records over arbitrarily long finite intervals can agree exactly while [the eventual dimensions differ](23-records.md#thm-records).
* **Which sets of frequencies?** For compact sets of irrational ratios, [packing dimension zero](24-criterion.md#thm-criterion) is equivalent to one input having smooth delay laws at all finite lengths on that set. An [infinite bank of memories](22-memory.md#thm-memory) gives a stronger observation property for a thinner class.

## Contents

1. [System and observable](01-system.md)
2. [An explicit Cantor set of maximal slopes](02-cantor.md)
3. [How large can the exceptional set be?](03-bound.md)
4. [Prescribing a compact set of exceptional directions](04-random.md)
5. [A single exceptional slope and its resolution scale](05-crossover.md)
6. [Exact dimensions in two published Chua examples](06-audit.md)
7. [Relation to previous work](07-references.md)
8. [Which compact sets support a prescribed dimension?](08-compact.md)
9. [A whole spectrum from one input](09-spectrum.md)
10. [A computable input for a positive-dimensional Cantor set](10-explicit.md)
11. [The Cantor law survives switching in Chua's circuit](11-switching.md)
12. [Resolving a whole Cantor set and timing the observation](12-observation.md)
13. [When can two clocks fill a volume?](13-volume.md)
14. [A sharp Cantor set of solid responses](14-interior.md)
15. [Equal spectra, different interiors](15-twins.md)
16. [What two sinusoids can do after switching](16-two-tones.md)
17. [Choosing the knot by changing the frequency](17-knots.md)
18. [How often can a response collapse to a curve?](18-rigidity.md)
19. [A critical Cantor set with jointly continuous time laws](19-critical.md)
20. [Where the missing dimension goes](20-velocity.md)
21. [Two clocks, full dimension at every finite delay length](21-delays.md)
22. [Infinite memory with smooth laws for every finite observation](22-memory.md)
23. [What finite records cannot identify](23-records.md)
24. [Exactly which frequency sets support arbitrarily many observations?](24-criterion.md)
25. [How fast can any predictor learn the next reading?](25-prediction.md)

## How large can one level be?

For one $2/3$-Hölder signal, the level set where the response has dimension $t$ has dimension

$$
\frac{2}{t-1}-\frac43,\qquad 2<t\le 5/2.
$$

At $t=5/2$ the level set is still uncountable. At $t=23/10$ its dimension is $8/39$. This is a conclusion about individual levels of the [same input](10-explicit.md#cor-computable-spectrum). It follows by combining the universal bound in Section 3 and the coding in Section 9.

## A prescribed compact set

Let $1/2<\alpha<1$. Among nonempty compact sets of irrational ratios, exactly the sets of *packing dimension zero* can support the maximum $1+1/\alpha$ everywhere with dimension two at every other irrational ratio, for a single $C^\alpha$ input in the central branch. More generally, if $E$ has equal Hausdorff and packing dimension $d<2(1-\alpha)$, the largest common dimension one can attain on $E$ is

$$
\boxed{\quad 1+\frac{1}{\alpha+d/2}\quad}.
$$

Indeed the upper bound follows by solving [(3.1)](03-bound.md#eq-slope-h) for $b$. The construction in Theorem [4.5](04-random.md#thm-rnd-packing) attains it simultaneously on $E$ and gives dimension two off $E$. In this statement $E$ is again nonempty and compact and the phase-image convention in Section 1 also permits rational parameters. Randomness is used to choose a single profile once. The evolution is deterministic thereafter.

![The golden-ratio fiber and the maximum common dimension](../figures/spectrum.png)

A. Sample points from the fiber with slope $\varphi$ in Section [2](02-cantor.md). B. The sharp bound for $\alpha=2/3$ and $\dim_{\rm H} E=\dim_{\rm P} E=d<2/3$.

## Reading guide

Section [1](01-system.md) specifies the dynamics and observable. Section [2](02-cantor.md) gives the fully explicit construction. Sections [3](03-bound.md) and [4](04-random.md) prove the size bounds and the simultaneous realization theorem, including the endpoint characterization in Corollary [4.6](04-random.md#cor-rnd-characterization). Section [5](05-crossover.md) quantifies the resolution and time needed to detect an isolated exceptional slope. Section [6](06-audit.md) returns to the motivation, Examples 1 and 3 of [[1](07-references.md#ref-1)]. Their exact dimension is two even though a five-scale regression for Example 3 can give $2.51$.

[Section 8](08-compact.md) takes up irregular compact sets. A dyadic covering formula optimizes the minimum dimension, while a separate necessary and sufficient test handles exact equality. [Section 9](09-spectrum.md) prescribes many values at once. [Section 10](10-explicit.md) chooses coefficients deterministically and proves that a finite laboratory example has a computable continuation.

[Section 11](11-switching.md) uses a separate input with four genuine branch crossings per turn. [Section 12](12-observation.md) gives joint resolution bounds for a regular Cantor set from Section 4, including the computable choice of Section 10. Filling times depend on the continued fractions of the frequency ratio.

## Scope

The default observable is the projection onto the three circuit coordinates. Sections 20–25 specify when observations include derivatives, delays, memory or a time interval. The stable central response model applies unless switching is explicitly allowed, as in Sections 11, 16 and 18. The distinction between a physical orbit closure, an invariant graph and a time law matters throughout. A fractal image alone establishes neither chaos nor global attraction. This is a working manuscript. The accompanying tests check finite identities and computations. They do not certify the proofs.

[Start with the system and observable →](01-system.md) · [Verification notes](../CHECKS.md) · [Related literature](../PRIOR-ART.md)
