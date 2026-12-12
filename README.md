# Cantor sets of exceptional frequency ratios in a forced Chua system

[Full article and proofs](https://griboedow.github.io/research/chua-cantor-spectrum/docs/README.html) · [По-русски](README.ru.md) · [Literature check](PRIOR-ART.md) · [Proof checks](CHECKS.md)

Keep the circuit and its two-phase input fixed. Turn only the second clock, so the two angular speeds are $1$ and $\lambda$. Can the dimension of a steady trajectory closure jump at precisely the points of a Cantor set?

**Yes.** Each row below uses a different input. A single profile in each row works simultaneously for every slope. Each exceptional set consists entirely of irrationals. Dimensions refer to the three state coordinates and agree in the Hausdorff, lower box and upper box senses.

| Input regularity | Dimension of the Cantor set | On the set | At every other irrational ratio | Construction |
|---|---:|---:|---:|---|
| 2/3 | 0 | 5/2 | 2 | [Explicit formula, §2](docs/02-cantor.md) |
| 2/3 | 1/3 | 11/5 | 2 | [Random series, §4.3](docs/04-random.md#cor-positive-cantor) |
| 13/24 | 1/4 | 5/2 | 2 | [Base-16 variant, §4.3](docs/04-random.md#cor-positive-cantor) |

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

## Observable and limitations

The drive enters only the third equation. The solution stays in the central linear branch of Chua's piecewise linear system and attracts nearby solutions with the same phases exponentially. Fractal geometry here does not establish chaos. For a rational ratio, a single stationary trajectory is periodic and its image has dimension at most one. The full phase image can be larger.

The [single-slope experiment](docs/05-crossover.md) proves a resolution crossover at order $|\lambda-\varphi|^{2/3}$. Its covering law is specific to that profile. The [published-example audit](docs/06-audit.md) derives dimension two in two other examples. A five-scale fit for Example 3 still gives 2.5057102 using direct evaluation of the steady Fourier solution.

## Reproduce

Python 3.10+ and NumPy suffice for the tests and the numerical audit. Matplotlib generates the figure.

```sh
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python -m src.audit
python -m scripts.figures
```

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

The seeded example illustrates the construction. No particular pseudorandom seed is claimed to realize the infinite theorem. Every finite Fourier truncation is smooth. Floating-point addition to the golden ratio can already hide the second address digit of the explicit Cantor set.
