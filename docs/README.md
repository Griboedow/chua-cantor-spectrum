# Exceptional frequency ratios in the forced Chua system

Research draft · 12 December 2026 · [По-русски](../README.ru.md)

Fix a scalar two-phase input and vary only the speed of the second clock. Which ratios make the closure of the steady response fractal in physical space? We give an explicit $2/3$-Hölder input for which the dimension equals $5/2$ precisely on an uncountable Cantor set and equals two at all other irrational ratios. A second construction realizes dimension $11/5$ on a Cantor set of dimension $1/3$. In both cases the Hausdorff and box dimensions agree. The response is locally exponentially stable.

## Contents

1. [System and observable](01-system.md)
2. [An explicit Cantor set of maximal slopes](02-cantor.md)
3. [How large can the exceptional set be?](03-bound.md)
4. [Prescribing a compact set of exceptional directions](04-random.md)
5. [A single exceptional slope and its resolution scale](05-crossover.md)
6. [Exact dimensions in two published Chua examples](06-audit.md)
7. [Relation to previous work](07-references.md)

## Main result

Let $1/2<\alpha<1$. Among nonempty compact sets of irrational ratios, exactly the sets of *packing dimension zero* can support the maximum $1+1/\alpha$ everywhere with dimension two at every other irrational ratio, for a single $C^\alpha$ input in the central branch. More generally, if $E$ has equal Hausdorff and packing dimension $d<2(1-\alpha)$, the largest common dimension one can attain on $E$ is

$$
\boxed{\quad 1+\frac{1}{\alpha+d/2}\quad}.
$$

Indeed the upper bound follows by solving [(3.1)](03-bound.md#eq-slope-h) for $b$. The construction in Theorem [4.5](04-random.md#thm-rnd-packing) attains it simultaneously on $E$ and gives dimension two off $E$. In this statement $E$ is again nonempty and compact and the phase-image convention below also permits rational parameters. Randomness is used to choose a single profile once. The evolution is deterministic thereafter.

![The golden-ratio fiber and the maximum common dimension](../figures/spectrum.png)

A. Sample points from the fiber with slope $\varphi$ in Section [2](02-cantor.md). B. The sharp bound for $\alpha=2/3$ and $\dim_{\rm H} E=\dim_{\rm P} E=d<2/3$.

## Reading guide

Section [1](01-system.md) specifies the dynamics and observable. Section [2](02-cantor.md) gives the fully explicit construction. Sections [3](03-bound.md) and [4](04-random.md) prove the size bounds and the simultaneous realization theorem, including the endpoint characterization in Corollary [4.6](04-random.md#cor-rnd-characterization). Section [5](05-crossover.md) quantifies the resolution and time needed to detect an isolated exceptional slope. Section [6](06-audit.md) returns to the motivation, Examples 1 and 3 of [[1](07-references.md#ref-1)]. Their exact dimension is two even though a five-scale regression for Example 3 can give $2.51$.

## Scope

The conclusions concern the projection onto the three circuit coordinates. The examples use a rough input and remain in one linear branch. They do not establish chaotic dynamics, switching, or the dimension of a global attractor. This is a working manuscript. The accompanying tests check finite identities and computations. They do not certify the proofs.

[Start with the system and observable →](01-system.md) · [Verification notes](../CHECKS.md) · [Related literature](../PRIOR-ART.md)
