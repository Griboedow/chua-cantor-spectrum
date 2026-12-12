# Cantor sets of exceptional frequency ratios in a forced Chua system

[Full article and proofs](https://griboedow.github.io/research/chua-cantor-spectrum/docs/README.html) · [Literature check](PRIOR-ART.md) · [Proof checks](CHECKS.md)

Two clocks drive a Chua circuit. Vary only the second frequency. One signal selects a plain torus, a trefoil tube and a figure-eight tube in successive frequency windows. On an irrational Cantor set the **same signal** gives a trajectory closure containing an open ball. For a $1/10$-Hölder input that set can have dimension $4/5$, the largest possible. The density of the entire steady time law can vary continuously with both the frequency ratio and the physical state.

[Knots and a solid in one system](docs/17-knots.md#cor-knot-solid) · [Sharp bound](docs/14-interior.md#cor-sharp-solid) · [Joint densities](docs/19-critical.md#thm-joint-critical)

## Two hidden angles and a hundred readings

At the golden ratio, one specially constructed voltage is analytic in time. **Any hundred distinct samples have a smooth density in a hundred dimensions** under uniform initial phase. The same holds for any finite number of samples. Almost every such record leaves a set of possible initial phases of Hausdorff dimension two. The infinite sampled past recovers the phase exactly.

[Delay theorem](docs/21-delays.md#thm-delays) · [Sharp prediction rate for a variant](docs/25-prediction.md#thm-prediction) · [Which compact sets of ratios work?](docs/24-criterion.md#thm-criterion)

| Experiment | Conclusion |
|---|---|
| Record one state and two velocities in the original examples | Changing the delay from $1/10$ to $1/9$ of a turn changes the dimension [from $7/3$ to $5/2$](docs/20-velocity.md#cor-three-velocity). |
| Observe a complete continuous trace with unknown forcing | [Exactly matching records](docs/23-records.md#thm-records) can hide distinct asymptotic dimensions at the measured ratio itself. |
| Store one signal in a bank of decaying memories | [The state is a topological torus](docs/22-memory.md#thm-memory) of infinite Hausdorff dimension on an explicit Cantor set. Every bounded linear surjection onto a finite-dimensional space yields a smooth density there. |

## Which measurements distinguish the shapes?

Two drives can have identical Fourier magnitudes and identical second-order statistics at all time lags, yet give a two-dimensional surface in one case and an open set in the other. [Move along the two paths](https://griboedow.github.io/research/chua-cantor-spectrum/docs/15-twins.html#phase-twins) to see how alignment of the phases changes the image.

A stronger [countable construction](docs/15-twins.md#thm-dense-code) hides a choice of dimension $5/2$ or a solid at every ratio on a prescribed countable list. Even all third-order moments coincide. The fourth-order lag function of one coordinate at one irrational ratio identifies the choices within this family.

## Where the boundary lies

| Input regularity | Possible interior in the central response |
|---|---|
| $0<\alpha<1/2$ | The largest Hausdorff dimension of the set of ratios is [$1-2\alpha$](docs/14-interior.md#cor-sharp-solid). |
| $\alpha=1/2$ | [Exactly the at most countable sets](docs/13-volume.md#thm-volume-countable) occur, including dense ones. A continuous density on all of space is impossible. |
| $\alpha>1/2$ | Every phase image has [volume zero](docs/13-volume.md#thm-volume-bound). |

With only [two sine waves and full switching](docs/16-two-tones.md#thm-two-tones), continuous stationary graphs still project to sets of zero volume. A jump above dimension two would require a neutral scalar exponent and about 12.69% to 14.29% of the time outside the central region. Existence in the remaining parameter range is open. For general two-angle signals even a [collapse to a curve](docs/18-rigidity.md#thm-curve) has a restriction. It can happen at most once unless the drive factors through a single integer angle.

## A continuum of exact dimensions

A different fixed $2/3$-Hölder signal realizes **every dimension from 2 to 2.5** for the steady trajectory closure. For every $2<t\le 5/2$, the ratios giving exactly $t$ form an irrational Cantor set of dimension $2/(t-1)-4/3$. Each level simultaneously reaches its sharp Hausdorff bound.

[Explore the spectrum online](https://griboedow.github.io/research/chua-cantor-spectrum/docs/09-spectrum.html#levels) · [Read the proof](docs/09-spectrum.md#thm-full-spectrum) · [How to select the coefficients](docs/10-explicit.md#cor-computable-spectrum)

## Three simpler experiments

Each row uses a different profile in the third channel. Within each experiment the profile is fixed for all slopes. Dimensions here are measured in the three state coordinates and agree in the Hausdorff and both box senses.

| Input regularity | Dimension of the Cantor set | On the set | At every other irrational ratio | Construction |
|---|---:|---:|---:|---|
| 2/3 | 0 | 5/2 | 2 | [Explicit formula, §2](docs/02-cantor.md) |
| 2/3 | 1/3 | 11/5 | 2 | [Computable series, §10](docs/10-explicit.md#thm-computable) |
| 13/24 | 1/4 | 5/2 | 2 | [Base-16 variant, §10](docs/10-explicit.md#thm-computable) |

![Marked points in the golden-ratio fiber and the exact dimension bound for 2/3-Hölder inputs](figures/spectrum.png)

**Status** · Research draft, 12 December 2026. The proofs have been checked internally. The work has no external peer review or machine-checked proof. Priority remains open.

## What makes the jump possible?

In the central branch each forcing mode with indices $(p,q)$ is filtered at temporal frequency $p+\lambda q$. High spatial frequencies can pass through the circuit when this sum stays small. The [Fourier construction](docs/04-random.md) allocates such modes to a prescribed set of ratios. Independent coefficients make it possible to prove a lower bound for all its members with a single input. Once the coefficients are chosen, time evolution is deterministic.

The [explicit construction](docs/02-cantor.md) instead builds a family of short parallel segments for each slope. Sparse address digits select a slope, leaving a full-dimensional set of transverse coordinates. The input encodes a rough planar arc on those coordinates. A quantitative recurrence estimate keeps previous visits from destroying the separation of states.

For a nonempty compact set $E$ of irrational slopes with equal Hausdorff and packing dimension $d<2(1-\alpha)$ and $1/2<\alpha<1$, the largest common dimension achievable on $E$ is

$$
1+\frac{1}{\alpha+d/2}.
$$

This follows from [Theorem 3.1](docs/03-bound.md#thm-direction-bound) and [Theorem 4.5](docs/04-random.md#thm-rnd-packing). At the maximum $1+1/\alpha$, a compact exceptional set is realizable exactly when its packing dimension is zero. Zero-dimensional Cantor sets are uncountable.

## What changes on a more irregular set?

Two Cantor sets of frequency ratios can have the same Hausdorff dimension zero and packing dimension $1/3$, yet give different optimal guarantees. The best minimum Hausdorff dimensions of the response are $11/5$ and $38/17$ in the [two examples](docs/08-compact.md#two-compact-sets). A mixed-scale covering cost measures the difference.

- [Theorem 8.2](docs/08-compact.md#thm-profile-sharp) gives the attained maximum of the minimum Hausdorff dimension for every nonempty compact set. It gives the same optimum for the lower box dimension.
- [Theorem 8.3](docs/08-compact.md#thm-exact) characterizes exact equality of all three dimensions throughout an arbitrary set by a variational formula. It uses countable covers and limits of finite tables. The simpler formula need not be assumed to settle that stronger question.
- [Theorem 9.1](docs/09-spectrum.md#thm-spectrum) assigns different dimensions to different slopes under a packing bound on the superlevel sets.

## Two tests of the model

**Switching.** [Theorem 11.1](docs/11-switching.md#thm-switching) preserves the explicit $5/2$ versus $2$ law through four crossings per cycle. The sufficient overshoot parameter is extremely small. Ordinary double precision cannot resolve that construction.

**Observation time.** For the base-eight input, with distance $\delta$ from the exceptional set, the leading crossover scale is $\varepsilon=\delta^{5/6}$. The typical filling time on the set is $\varepsilon^{-6/5+o(1)}$. [Section 12](docs/12-observation.md) gives uniform covering estimates and the individual time exponents for every irrational slope in $[1,2]$.

## Observable and limitations

The default drive enters the third equation. The published examples in Sections 6, 20 and 23 also drive the second equation. Sections 11, 16 and 18 also consider switching. In the small central constructions the stationary responses attract nearby states at equal phases exponentially. Fractal geometry here does not establish chaos. For a rational ratio, a single stationary trajectory is periodic and its image has dimension at most one. The full phase image can be larger.

The [single-slope experiment](docs/05-crossover.md) proves a resolution crossover at order $|\lambda-\varphi|^{2/3}$. Its covering law is specific to that profile. The [published-example audit](docs/06-audit.md) derives dimension two in two other examples. A five-scale fit for Example 3 still gives 2.5057102 using direct evaluation of the steady Fourier solution.

## Reproduce

Python 3.10+ and NumPy suffice for the tests and the numerical audit. Matplotlib generates the figure.

```sh
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python -m src.audit
python -m src.prediction
python -m src.twins
python -m src.spectrum 23/10 --depth 24 --limit 4
python -m scripts.figures
```

The spectrum command prints exact binary prefixes of ratios giving dimension 2.3. The intervals contain such ratios, and most numbers inside an interval need not have that dimension. The command evaluates the digit rule, not the infinite forcing.

The [chapter sources](docs/README.md) include all proofs and references. The test suite includes the full $3011^2$ phase grid. Compare [the reference counts](data/example3.csv). The [checks and limitations](CHECKS.md) describe what the tests establish.

```python
from fractions import Fraction
from src.geometry import angle_offset, forcing, target_state
from src.series import make_series, resonant_indices

# Explicit drive in radians. A local target state omits old returns and the background.
print(forcing(0.0, 0.0), target_state(0.5, Fraction(3, 8)))
print(angle_offset(Fraction(3, 8)))  # exact finite correction to the golden ratio

# A separate finite Fourier prefix for the base-eight construction.
model = make_series(max_level=10, seed=7)
print(resonant_indices(6), model.x_bound)
print(model.forcing(0.1, 0.7), model.response(0.1, 0.7, slope=1.3))
```

The [level-ten example has a computable continuation](docs/10-explicit.md#cor-prefix). It uses the selection rule after the fixed finite prefix. Simply continuing the random stream has no such guarantee. The bit-selection procedure is computationally prohibitive. Every finite Fourier truncation is smooth. Floating-point addition to the golden ratio can already hide the second address digit of the explicit Cantor set.
