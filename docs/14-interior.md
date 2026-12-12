# 14. A sharp Cantor set of solid responses

[Article contents](README.md) · Section 14 of 25

A dense wire can have a solid closure. How large can the set of frequency ratios be if each closure must contain a ball, with the time spent in small regions described by a continuous density? The bound from [Section 13](13-volume.md#thm-volume-bound) is attained.

<a id="thm-solid"></a>

### Theorem 14.1 · A simultaneous density theorem

Let $0<\alpha<1/2$. Suppose a nonempty compact $E\subset\mathbb R$ is the union of a finite or countable family of nonempty compact sets $E_j$ with

$$
d_j=\overline{\dim}_{\rm B}E_j<1-2\alpha .
$$

There is one arbitrarily small scalar $C^\alpha$ input in the third channel with the following properties.

* For **every** $\lambda\in E$, the pushforward of normalized phase area has a continuous density in $\mathbb R^3$. Its support $S_\lambda$ is the closure of its interior and contains an open ball. The densities are jointly continuous in state and slope on each $\mathbb R^3\times E_j$.
* For **every** $\lambda\notin E$, the response is $C^1$ and $S_\lambda$ has Hausdorff and box dimensions two.
* At irrational ratios these are the actual steady time laws and trajectory closures.

This works for all compact $E$ of packing dimension strictly below $1-2\alpha$, by the countable-cover definition in [Section 4.4](04-random.md#thm-rnd-packing). Intersect the cover sets with $E$ and take closures. Upper box dimension is unchanged by closure.

<a id="cor-sharp-solid"></a>

### Corollary 14.2 · The maximum is attained

For $0<\alpha<1/2$ the largest possible Hausdorff dimension of the set of irrational ratios with an open ball is

$$
\boxed{1-2\alpha}.
$$

The same maximum holds for positive volume and for a continuous density of the whole time law. A single example attains all three maxima, with the same exceptional Cantor set. For $\alpha=1/10$ the set has dimension $4/5$.

**Construction of the set.** Choose $0<d_j\uparrow 1-2\alpha$ strictly below the limit and an irrational $\lambda_*$. Place a copy of the two-piece Cantor set of similarity ratio $2^{-1/d_j}$ inside $(\lambda_*+2^{-j},\lambda_*+2^{-j+1})$. Choose the translations to avoid all rationals, possible since each copy has length measure zero and there are only countably many forbidden translates of that null set in translation space. The cylinders at depth $n$ have comparable diameter and separation of order $2^{-n/d_j}$ and mass $2^{-n}$, giving both dimensions $d_j$. Include the singleton $\{\lambda_*\}$ as one additional piece. This compact perfect nowhere dense union has the claimed dimension by countable stability. Apply the theorem and [the upper bound](13-volume.md#thm-volume-bound). This argument leaves joint continuity across the accumulating pieces unspecified. [Section 19](19-critical.md) gives another construction at equality. ∎

## 14.1 · Where the extra dimension comes from

At fixed slope write $t=a$, $r=b-\lambda a$. The state moves differentiably in $t$, and a random Fourier construction supplies two more directions through rough dependence on $r$. A naive three-dimensional estimate in $r$ alone would require $3(\alpha+d_j/2)<1$. We will integrate out **one** coordinate by monotonicity in $t$. The remaining cost is governed by $2(\alpha+d_j/2)<1$.

The proof follows the local-time approach to interiors of Gaussian images, for example [Shieh and Xiao (2006)](https://doi.org/10.4064/sm176-1-3). Here all three coordinates come from one scalar signal through the same filter. We prove conditional estimates below and use high moments to include every slope of each piece.

### A full band of transverse frequencies

Write $Q=2^n$, $n\ge0$. For $Q\le l<2Q$ let

$$
P_{j,n,l}=\{p\in\mathbb Z:\min_{\lambda\in E_j}|p+4l\lambda|\le1/2\},
\qquad N_{j,n}=\max_{Q\le l<2Q}|P_{j,n,l}|.
$$

For fixed $j$, $1\le N_{j,n}\le Q^{d_j+o(1)}$ by covering at scale $1/Q$. All $p$ have size $O_E(Q)$. Use independent standard real Gaussians for the real and imaginary parts of every label $Z_{jnlpk}$, including labels with the same frequency. Write $\langle k\rangle=1+|k|$. Set

$$
\begin{aligned}
b_{jn}&=\frac{2^{-j}Q^{-\alpha}}{(n+1)\sqrt{Q N_{j,n}}},\\
F_{n,k}(a,b)&=\operatorname{Re}\sum_j b_{jn}
\sum_{Q\le l<2Q}\sum_{p\in P_{j,n,l}}
\langle k\rangle^{-10} Z_{jnlpk} e^{i((p+k)a+4lb)},\\
F_n&=\sum_{k\in\mathbb Z}F_{n,k},\qquad
f=M\cos a+\cos(2a)+\cos b+\sum_{n\ge0}F_n .
\end{aligned}
\tag{14.1}
$$

The constant $M$ will be large. We work with the linear convolution and apply one common rescaling at the end.

For fixed $n,k$ one can group identical frequencies by square summation of the Gaussian coefficients. The pointwise variance is at most $C Q^{-2\alpha}\langle k\rangle^{-20}/(n+1)^2$. The Gaussian tail bound at $Q^{-\alpha}\langle k\rangle^{-9}$ is $2\exp(-c(n+1)^2\langle k\rangle^2)$. The Bernstein grid of [Section 4.1](04-random.md#eq-rnd-profile), here of size $O((Q+|k|)^2)$, gives almost surely $\|F_{n,k}\|_\infty\le C_f Q^{-\alpha}\langle k\rangle^{-9}$. Summing first in $k$ gives the corresponding bound for $F_n$ and gradient bound $C_f Q^{1-\alpha}$. Thus $f\in C^\alpha$. For a deterministic square-summable displacement $h$ of the underlying real coordinates, Cauchy–Schwarz gives

$$
\|F_{n,k}(h)\|_\infty\le C Q^{-\alpha}\langle k\rangle^{-10}\|h\|_2/(n+1).
\tag{14.2}
$$

Off $E$ restrict first to a compact slope interval at positive distance from $E$. Each high block with $|k|\le c Q$ for sufficiently small $c>0$ has $|p+k+4l\lambda|\gtrsim Q$. In either phase derivative of the output the multiplier is bounded, using [the transfer vector](04-random.md#eq-rnd-v) $v(\xi)=(i\xi I-B)^{-1}e_3$. Thus the same variance bound holds. Grid also in $\lambda$ at mesh $Q^{-4}$. The union bound is still summable. The slope Lipschitz bound on this phase derivative is at most $C Q^2\|F_{n,k}\|_\infty$ by differentiating the convolution and applying Bernstein twice, so the grid error is negligible. For $|k|>cQ$ sum the trivial bounds $C(Q+|k|)\|F_{n,k}\|_\infty$ directly. Countably many compact intervals give $C^1$ simultaneously off $E$. At $(s,1)$, $s=1,2$, the Fourier coefficient of $\partial_a U_\lambda\times\partial_b U_\lambda$ comes only from the two low modes $(s,0),(0,1)$, since the high vertical frequencies are nonzero multiples of four. Choose $s\ne\lambda$ and use the noncollinearity in [Section 4.1](04-random.md#eq-rnd-v). This proves the assertion outside $E$.

### A monotone coordinate on each patch

We localize in the Gaussian sample space to retain a uniformly directed motion. For an even integer $P>4/\alpha$ define

$$
L=\left(\sum_{n,k}Q^{\alpha P/2}\langle k\rangle^{6P}
\int_{\mathbb T^2}|F_{n,k}|^P\,d\sigma\right)^{1/P},
$$

where $\sigma$ is normalized Haar area. This is finite almost surely by the variance estimate. By Bernstein's inequality a disk of radius $c/(Q+|k|)$ around a maximum has at least half the maximum absolute value, so $\|F_{n,k}\|_\infty\le C (Q+|k|)^{2/P}\|F_{n,k}\|_P$. Consequently $\sum_{n,k}\|F_{n,k}\|_\infty\le C L$. By (14.2), $L(h)\le C_0\|h\|_2$ for deterministic displacements.

Choose a nonnegative smooth cutoff $G=\chi(L^P)\le1$ supported in $L\le R$ with $\mathbb E G>0$. Use also $0\le G_+\le1$ equal to one on $L\le R+C_0$ and zero beyond $R+C_0+1$, of the same form. In every finite-dimensional family of square-summable directions these weights are smooth. Derivatives of any fixed order $k$ of $G$ are bounded by $C_k\prod_i\|h_i\|_2$ and vanish outside $L\le R$. Indeed $L^P$ is a continuous polynomial on the weighted $L^P$ space of blocks, and Hölder bounds its derivatives there. We can take $\chi$ of Gevrey order two as in [Section 19](19-critical.md).

The derivative of the leading response in $t$ is $M\operatorname{Re}(i v(1)e^{it})$. Its norm is bounded below by $cM$, since the first two complex entries of $v(1)$ have nonreal ratio. The remaining velocity has norm at most $C(1+L)$ by the differential equation. Choose $M$ so large that, on $L\le R+C_0+1$, each of finitely many short intervals partitioning $[0,2\pi]$ admits a fixed signed coordinate in an orthonormal basis with $\partial_t X\ge1$ throughout that interval for every $r,\lambda$. Choose the basis once with each axis having nonzero third component, for example by taking the third column of the coordinate matrix equal to $(1,1,1)^\mathsf T/\sqrt{3}$. This choice matters for conditioning below. Subdivide further so its $t$-length is at most $1/4$. In the coordinates $(t,r)$ the rectangle $[0,2\pi]^2$ covers the torus once up to null sets. Partition also in $r$ into intervals of length $\le1/4$. Work on one rectangle $I\times J$, writing the ordered state as $(X,Y)$ with $Y$ the other two coordinates.

## 14.2 · Changing one observation while fixing the others

Fix $j$ and $\lambda\in E_j$. Choose

$$
\alpha+d_j/2<\gamma<1/2.
$$

At any $(t_*,r_*)\in I\times J$, a square-summable change of Gaussian coordinates of norm at most $C_j\delta^{-\gamma}$ can change the state by **any unit vector** there while leaving all observations with $|r-r_*|\ge\delta$ in the rectangle unchanged, for any $0<\delta\le1$. All constants here may depend on $\gamma$.

To see this, choose a real smooth bump on $(-1/2,1/2)$ with integral zero and value one at zero. Rescale it to width $\delta$ at $r_*$ and periodize with period $\pi/2$. No other copy reaches $J$. Its series is $\operatorname{Re}\sum_{l\ge1}c_l e^{4ilr}$ with

$$
|c_l|\le C_N\delta(1+l\delta)^{-N}
$$

for every $N$, by integration by parts. The zero mean removes the missing zero frequency.

For each $l$ choose a single $p$ with $|\xi|=|p+4l\lambda|\le1/2$. In flow coordinates that family has phases $4lr+(\xi+k)t$. A scalar first coordinate $H(t)$ determines the state by its first two derivatives,

$$
\mathcal J H=\left(H,\ \frac{H'+1.12H}{1.4},\
\frac{H''+1.12H'}{1.4}-H+\frac{H'+1.12H}{1.4}\right).
$$

It takes input $D(\partial_t)H/1.4$ to produce it. Choose a real quadratic $H$ with $\mathcal J H(t_*)$ equal to the target, with uniformly bounded coefficients. On a lifted interval about $I$, extend $e^{-i\xi t}H(t)$ by a smooth cutoff equal to one on $I$ and supported in an interval of length below $2\pi$, then periodize. Its coefficients $h_k$ decay faster than any power of $\langle k\rangle$ uniformly in all choices. Change $Z_{jnlpk}$ by

$$
\frac{c_l\, h_k D(i(\xi+k)) \langle k\rangle^{10}}{1.4 b_{jn}} .
$$

Indeed the response to each Fourier mode is given exactly by [the resolvent](04-random.md#eq-rnd-v). After summation the response change on the rectangle is the real bump times $\mathcal J H(t)$. Dependence of $h_k$ on $l$ through $\xi$ is allowed. Since $b_{jn}^{-1}\le C_j Q^{1/2+\gamma}$, the squared cost is at most

$$
C_j\sum_{l\ge1}|c_l|^2 l^{1+2\gamma}\le C'_j\delta^{-2\gamma}.
\tag{14.3}
$$

### Covariance consequences

Order $m$ observations by $r_1<\cdots<r_m$ in $J$ and allow the $t_i\in I$ to vary freely. Put $d_1=1$ and $d_i=r_i-r_{i-1}$ for $i>1$ **within this argument**, and $\delta_i=\min(1,\min_{a\ne i}|r_i-r_a|)$. Denote their $3m$-vector by $Z=(X,Y)$, now grouping the $m$ chosen coordinates first. Represent it as its deterministic mean plus a row operator $A$ applied to the Gaussian coordinates. The rows are square-summable. Conditional standard deviation given a list of other linear observations equals distance of the row to their span, by orthogonal projection.

The displacement above with $\delta=d_i$ fixes earlier observations and allows a shift of one coordinate leaving the others at that same point fixed. Thus each successive conditional standard deviation of $X_i$ given previous $X$ is at least $c_j d_i^\gamma$. For the two components of $Y_i$, condition on **all** $X$ as well as previous $Y$ components. To keep later $X$ fixed as well requires a refinement, given next.

**Preserving the clock on the whole rectangle.** Let $w$ be the signed unit vector giving $X$. For each of the two targets orthogonal to $w$, replace the quadratic by the solution of

$$
w\cdot\mathcal J H=0 .
$$

This is a homogeneous second-order scalar equation with leading coefficient $w_3/1.4\ne0$. At $t_i$, the desired vector determines $H,H'$ by the first two physical coordinates. The equation determines $H''$ with exactly the required third coordinate by orthogonality. All derivatives on the cutoff interval are uniformly bounded for each fixed order since the list of $w$ is finite. Thus (14.3) applies with $\delta=d_i$, and the change in $X$ vanishes for **every** $t,r$ in the rectangle, even at observations arbitrarily close on the right. This gives the same lower bound $c_j d_i^\gamma$ for both successive conditional deviations of $Y_i$.

Let $D_X$ and $D_Y$ be the positive square roots of the covariance determinants of $X$ and of $Y$ given $X$. By multiplying successive standard deviations,

$$
D_X^{-1}\le C^m\prod_i d_i^{-\gamma},\qquad
D_Y^{-1}\le C^{2m}\prod_i d_i^{-2\gamma}.
\tag{14.4}
$$

Finally a unit coordinate change at observation $i$ fixing **all** other observations costs at most $C\delta_i^{-\gamma}$ using the original quadratic. The minimum-norm lift through $A$ has at most that norm.

## 14.3 · Integrating the clock

Let $p_G(z)$ be the density of $Z$ weighted by $G$, without normalizing its mass. It depends on $\lambda$, $t_1,\ldots,t_m$ and $r_1,\ldots,r_m$. For $0<\eta<1$, any subset $S\subset\{1,\ldots,m\}$ and one coordinate derivative at each index in $S$, write $\partial_S$ for their product. Uniformly in the target $z=(x,y)\in\mathbb R^{3m}$ we have

$$
\int_{I^m}|\partial_S p_G(z)|\,d\mathbf t
\le C_{m,\eta}
\prod_i d_i^{-\gamma(2+\eta)}
\prod_{i\in S}\delta_i^{-\gamma}.
\tag{14.5}
$$

**Proof.** By orthogonal projection in the Gaussian coordinate space, take independent standard normal vectors $W,V$ of dimensions $m,2m$ spanning the clock rows and the residual rows. The remaining Gaussian variables, denoted by $H_0$, are independent of them. This is just the decomposition into finitely many orthonormal linear functionals and the remainder, defined by $L^2$ limits even with infinitely many labels. A target $z$ fixes $W=u$ and $V=v$, with $u$ depending only on $x$. Writing $\phi_s$ for the standard normal density in dimension $s$, we have

$$
p_G(z)=\frac{\phi_m(u)\phi_{2m}(v)}{D_X D_Y}
\mathbb E_{H_0}G(u,v,H_0).
$$

A derivative at $i$ changes $(u,v)$ by a vector of length $\le C\delta_i^{-\gamma}$ by the minimum-norm estimate. Differentiating the formula is justified by the bounded derivatives of the cutoff. The resulting absolute bound is

$$
C_m\prod_{i\in S}\delta_i^{-\gamma}
\frac{(1+|u|+|v|)^m\phi_m(u)\phi_{2m}(v)}{D_X D_Y}
\,\mathbb P_{H_0}\{L(u,v,H_0)\le R\}.
$$

If the event holds, then $G_+(u,v',H_0)=1$ for every $|v'-v|\le1$ by (14.2) and the bound on $L(h)$. Thus the last probability is at most

$$
\min\left(1,\frac{\mathbb E[G_+\mid W=u]}{\mathbb P\{|V-v|\le1\}}\right).
$$

Bound the minimum by the ratio raised to $1-\eta$. The denominator before exponentiation is at least $c_m e^{-(|v|+1)^2/2}$ by the minimum of the density on that ball. Gaussian decay absorbs the polynomial in $v$ and a fraction $\eta$ of the decay in $u$ absorbs its polynomial. With $p_{X,+}$ the density of the clock observations weighted by $G_+$, we obtain the bound

$$
C_{m,\eta}\prod_{i\in S}\delta_i^{-\gamma}
D_Y^{-1} D_X^{-\eta}\, p_{X,+}(x)^{1-\eta}.
$$

For every sample with $G_+>0$ the product change of variables $t_i\mapsto X(t_i,r_i)$ has Jacobian at least one. Therefore $\int_{I^m} p_{X,+}(x)\,d\mathbf t\le1$ almost everywhere in $x$, by testing against nonnegative functions. This holds everywhere by continuity in $x$ for fixed distinct $\mathbf r$, from the projection formula and (14.4) by dominated convergence. Integrate the last display by Hölder and use (14.4) to get (14.5). ∎

## 14.4 · From moments to a single input

Choose $\eta,\tau\in(0,1)$ small enough that $\gamma(2+\eta+2\tau)<1$. Write $\mu_\lambda$ for the image of normalized Haar area. Let $p_h=\psi_h*\mu_\lambda$ with $\psi_h(z)=h^{-3}\psi(z/h)$ for a smooth nonnegative probability kernel supported in the unit ball. For even $m\ge2$,

$$
\mathbb E\big[G |p_h(z)-p_{h/2}(z)|^m\big]\le C_m h^{m\tau}.
\tag{14.6}
$$

Indeed work on each rectangle separately, using the finite-sum inequality for the $m$-th power. Expand the power for a rectangle, using $m$ integration points. Sort the $r_i$ at cost $m!$ and discard the null diagonals. After conditioning on the target values by the density formula, changing variables in the kernels gives the mixed difference of $p_G$ over the $m$ target vectors, averaged against $\prod_i\psi(u_i)\,d\mathbf u$. Each target varies between $z-hu_i$ and $z-hu_i/2$ in the patch coordinates. Use the fundamental theorem of calculus at indices with $h\delta_i^{-\gamma}\le1$ and the triangle inequality at all others. The intermediate targets are independent of $\mathbf t$. Hence (14.5) gives after integration in $\mathbf t$ an upper bound

$$
C_m \prod_i d_i^{-\gamma(2+\eta)}\prod_i\min(1,h\delta_i^{-\gamma})
\le C_m h^{m\tau}\prod_i d_i^{-\gamma(2+\eta+2\tau)}.
$$

Each gap is nearest to at most its two endpoints. The ordered integral in $\mathbf r$ is finite since the gap exponents are below one. This proves (14.6).

Use the probability law weighted by $G/\mathbb E G$. At $h=2^{-l}$ take an $h^{6/\alpha}$-net in $E_j$ and a mesh of width $h^6$ in a fixed state cube containing all images on the support of $G$ with margin two. There are $O(h^{-18-6/\alpha})$ target pairs. Take an even $m$ with $m\tau/2>18+6/\alpha$. Markov's inequality at threshold $h^{\tau/2}$ and Borel–Cantelli give this error bound for all sufficiently fine nets almost surely. By the convolution estimate [in Section 4](04-random.md#eq-rnd-continuity) and the kernel gradient,

$$
|p_h(\lambda,z)-p_h(\lambda',z')|
\le C_f h^{-4}(|z-z'|+|\lambda-\lambda'|^\alpha).
$$

This costs only $O_f(h^2)$ to pass from the nets to all pairs, including for $p_{h/2}$. The summable uniform differences give a jointly continuous limit on $E_j\times\mathbb R^3$. Testing the approximate identity against continuous compactly supported functions proves that the limit is a density at each slope. The intersection over $j$ still has full weighted probability, as do the regularity and rank events. Densities agree on overlaps by continuity.

Choose one such realization and rescale by one positive constant into [the central regime](01-system.md#eq-response). The support of the time law at an irrational slope equals the entire phase image since Haar area has full support. The same holds for the phase law at every slope. Where a continuous density exists, its positivity set is open, nonempty by unit mass, and dense in the support. This proves Theorem 14.1. ∎

---

[← Volume bounds](13-volume.md) · [Article contents](README.md) · [Equal spectra →](15-twins.md)
