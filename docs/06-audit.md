# 6. Exact dimensions in two published Chua examples

[Article contents](README.md) · Section 6 of 19

In Examples 1 and 3 of [[1, Sections 5.1 and 5.3](07-references.md#ref-1)], the phases, in radians, evolve as $(a,b)=(t,\varphi t)$ with $\varphi=(1+\sqrt{5})/2$. We allow any irrational ratio $\lambda$ in place of $\varphi$. Both examples drive the second and third coordinates. Using $\mathbb T=\mathbb R/(2\pi\mathbb Z)$ and the Weierstrass series of [[1, Eq. (32)](07-references.md#ref-1)], write

$$
\begin{aligned}
w(v)&=\sum_{k=1}^{\infty}10^{-2k/3}\cos(10^k v),\qquad
q_1(a)=1,\quad q_3(a)=\sin a,\\
F^{(j)}(a,b)&=
\left(0,\frac{w(a)}7+\frac{\cos b}{25},\frac{w(b)}7\,q_j(a)\right).
\end{aligned}
$$

We consider the closure in the three state coordinates, without appending the phase variables.

<a id="thm-published-audit"></a>

### Theorem 6.1 · Dimension two in Examples 1 and 3

For $j\in\{1,3\}$ and every irrational $\lambda$, the locally exponentially attracting central response to $F^{(j)}$ has trajectory closure of Hausdorff, lower box and upper box dimensions exactly $2$. The same is true of the closure of the forward orbit started at zero, for every initial phase.

**Proof.**

### Central confinement

Let $G(s)=(sI-B)^{-1}$ and $D(s)=\det(sI-B)=s^3+6.92s^2+12.096s+1.12$. The two transfer functions to the first state coordinate are

$$
G_{12}(s)=\frac{1.4(s+4.8)}{D(s)},\qquad
G_{13}(s)=\frac{1.4}{D(s)}.
$$

The values of $D$ at $0,-1,-3,-4$ are $1.12,-5.056,0.112,-0.544$, respectively. Therefore $D(s)=(s+a_1)(s+a_2)(s+a_3)$ for $0<a_1<1<a_2<3<a_3<4$. The inverse Laplace transform of $G_{13}$ is a positive multiple of a convolution of three decaying exponentials. The identity

$$
G_{12}(s)=\frac{1.4}{(s+a_1)(s+a_2)}+(4.8-a_3)G_{13}(s)
$$

proves positivity for the other kernel as well. Their $L^1(0,\infty)$ norms equal $G_{12}(0)=6$ and $G_{13}(0)=1.25$. Since $\|w\|_\infty\le (10^{2/3}-1)^{-1}<0.28$, both the complete bounded linear response and the linear solution from zero satisfy

$$
|x(t)|\le 6\|F^{(j)}_2\|_\infty+1.25\|F^{(j)}_3\|_\infty
< 6(0.08)+1.25(0.04)=0.53.
$$

For the latter solution one simply truncates the causal convolution at $t$. Both solutions stay in $|x|<1$ and hence solve the full Chua equations. Exponential decay of $e^{Bt}$ and the uniform margin from the two switching planes give local exponential attraction. The same kernel argument gives the useful sufficient condition $\|f\|_\infty<0.8$ for central confinement when only $e_3 f$ is applied.

### Regularity

Suppress $j$ and write $U_\lambda$ for the steady response on $\mathbb T^2$. With Fourier modes $e^{i(m_1a+m_2b)}$,

$$
\widehat U_\lambda(m)=G(i\Omega_m)\widehat F(m),\qquad
\Omega_m=m_1+\lambda m_2.
$$

The common input modes are $(\pm10^k,0)$ and $(0,\pm1)$. The third channel adds $(0,\pm10^k)$ in Example 1 and $(\pm1,\pm10^k)$ in Example 3, with $k\ge1$. On either support, for fixed $\lambda\ne0$ and sufficiently large $|m|$, we have $|\Omega_m|\ge c_\lambda |m|$ with $c_\lambda>0$. The finitely many remaining modes are harmless since $B$ is Hurwitz. Absolute summability of $\widehat F$ and $\|G(i\Omega)\|=O(|\Omega|^{-1})$ at infinity imply $\sum_m |m|\|\widehat U_\lambda(m)\|<\infty$. Thus $U_\lambda$ is $C^1$. By density of the irrational phase orbit the closure of the steady trajectory is $U_\lambda(\mathbb T^2)$, with upper box dimension at most $2$.

### Rank

The Fourier coefficient at $(10,1)$ of $\partial_a U_\lambda\times\partial_b U_\lambda$ is

$$
-10\,\widehat U_\lambda(10,0)\times\widehat U_\lambda(0,1).
$$

Indeed, only $(10,0)+(0,1)$ contributes. The reversed ordering is killed by differentiation. The cross product here is extended complex bilinearly. Each vector is a nonzero multiple of $G(i\Omega)e_2$, whose first component is nonzero and whose ratio of second to first component equals $(i\Omega+1.12)/1.4$. The frequencies $10$ and $\lambda$ differ, so this coefficient is nonzero. The real map $U_\lambda$ has rank two somewhere. A projection onto a suitable pair of coordinates then contains an open set, giving the Hausdorff lower bound $2$.

### The transient

The zero-start trajectory has the same limit set as the steady response because their difference decays exponentially. For small $\varepsilon$ the tail after $O(\log(1/\varepsilon))$ time lies within $\varepsilon$ of that set. The earlier part has bounded speed and needs only $O(\varepsilon^{-1}\log(1/\varepsilon))$ balls of radius $\varepsilon$. Adding this part does not change the dimension bounds. ∎

## 6.1 · A finite-scale check for Example 3

At $\lambda=\varphi$, the linear fit in [[1, Section 5.3, Fig. 7](07-references.md#ref-1)] gave approximately $2.51$, close to the upper bound $5/2$ from [[1, Eq. (33)](07-references.md#ref-1)]. Theorem [6.1](06-audit.md#thm-published-audit) leaves that upper bound intact and shows it is strict in this example.

We evaluated the Fourier solution with $1\le k\le10$ on the uniform $3011\times3011$ phase grid with origin zero. This is an independent calculation on the torus. The published experiment integrated a trajectory from zero. We used the same coordinate factor $25$ and five side lengths $\varepsilon_l=2^{-l/2}$, $l=10,\dots,14$. For grid offset $b_0$ the cell index is the componentwise floor of $25U_\varphi/\varepsilon_l+b_0(1,1,1)$. We regressed log counts on $\log(1/\varepsilon_l)$ with a free intercept.

| Offset | $l=10$ | $11$ | $12$ | $13$ | $14$ | Slope |
|---|---:|---:|---:|---:|---:|---:|
| $0$ | 1284 | 2890 | 6866 | 16697 | 41061 | 2.5057102 |
| $1/2$ | 1249 | 2825 | 6805 | 16725 | 40939 | 2.5269889 |

For $k>10$ all omitted frequencies have modulus at least $10^k$. Since $\|B\|_2\le\|B\|_{\mathrm F}<6$, the Neumann series gives $\|G(i\Omega_m)\|_2\le2/10^k$. Before coordinate scaling the uniform truncation error is at most $(4/7)\sum_{k>10}10^{-5k/3}<2.8\cdot10^{-19}$. This bound applies to the Fourier tail only. The counts are floating-point observations on a finite sample. Their proximity to the published fit shows that a slope near $2.51$ can arise without a time integrator. It does not identify a unique cause of the discrepancy.

[Reference counts](../data/example3.csv) · [Reproduce this calculation](../README.md#reproduce)

---

[← Resolution and time](05-crossover.md) · [Article contents](README.md) · [Related work →](07-references.md)
