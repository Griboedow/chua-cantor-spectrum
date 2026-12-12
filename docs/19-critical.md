# 19. A critical Cantor set with jointly continuous time laws

[Article contents](README.md) · Section 19 of 25

At the largest possible Hausdorff dimension there is a stronger question. Can **every** small piece of the Cantor set have this same dimension, with the time densities changing continuously over the entire set? This prevents building the example by adjoining a sequence of smaller-dimensional sets at one limit point.

<a id="thm-joint-critical"></a>

### Theorem 19.1 · A logarithmic sufficient condition

Let $0<\alpha<1/2$, $d=1-2\alpha$, and let $E\subset\mathbb R$ be a nonempty compact set. Suppose its covering numbers satisfy

$$
N_{2^{-n}}(E)\le C\,2^{dn}(1+n)^{-1000},\qquad n\ge0 .
\tag{19.1}
$$

There exists one arbitrarily small scalar $C^\alpha$ input such that

* on $E$, the pushforward of normalized phase area has a density $\rho(\lambda,z)$ jointly continuous on $E\times\mathbb R^3$,
* off $E$, the response is $C^1$ and the phase image has Hausdorff and box dimensions two.

Each image on $E$ is the closure of its interior. All contain balls of a common positive radius, with centers allowed to depend on the slope. At irrational slopes these are the actual steady time laws and trajectory closures.

The power $1000$ keeps the moment estimates simple. No optimal logarithmic power is asserted. In particular (19.1) implies $\mathcal H^d(E)=0$ and does not settle the case of a $d$-Ahlfors regular set.

### A Cantor set to which the theorem applies

For all large integers $n$ prescribe the number of free binary digits among the first $n$ to be

$$
a_n=\lfloor dn-1000\log_2(n+1)\rfloor .
$$

Begin where this quantity is positive and successive increments belong to $\{0,1\}$. Choose any initial free digits giving the specified initial count, then make digit $n$ free just when $a_n-a_{n-1}=1$. Set every other digit to zero. At level $n$ there are $2^{a_n}$ dyadic cylinders and each has mass $2^{-a_n}$ for independent fair choices of the free digits. An interval of length $2^{-n}$ meets at most three such dyadic intervals. For every $s<d$ this gives a mass bound $C_s r^s$ on intervals of length $r$. Counting the same cylinders from above proves (19.1) and equality of Hausdorff and box dimensions with $d$. Every fixed cylinder has the same dimensions, since fixing a finite prefix changes the counts by only a constant factor.

There are infinitely many free and fixed positions. This gives a perfect compact null set. Translate it to avoid every rational, as in [Section 14](14-interior.md#cor-sharp-solid). Every nonempty relatively open subset contains a cylinder and thus has Hausdorff dimension $d$. By Baire's theorem it cannot be covered by countably many compact subsets of upper box dimension strictly less than $d$.

For any chosen slope in this set, joint continuity and unit mass give a neighborhood of slopes and an open ball of states on which the density is bounded below by the same positive constant. Thus a **single ball** is visited in the sense of dense steady motion at every slope of some cylinder of dimension $d$. Compactness gives the common radius in the theorem by taking a finite subcover. The dimension is maximal by [Section 13](13-volume.md#thm-volume-bound).

## 19.1 · Keeping the constants as the moment order grows

Use the construction (14.1) of [Section 14](14-interior.md) with one packet $E_1=E$. The estimates giving input regularity, smoothness and rank off $E$ use no strict dimension inequality. For $Q=2^n$ the covering assumption gives $N_{1,n}\le C Q^d(n+1)^{-1000}$ since each covering interval contributes only a bounded number of integers $p$ for each $l$. Thus

$$
b_{1n}\ge c Q^{-1}(n+1)^B,\qquad B=499 .
\tag{19.2}
$$

The constants below may depend on the set, $\alpha$ and the fixed construction. They are independent of the slope in $E$, the points and the moment order $m$. In this section $Z$ is the sequence of independent real standard Gaussian coordinates, with each complex label split into two such coordinates. A displacement $h$ belongs to the real Hilbert space $\ell^2$ of these coordinates. For $h\in\ell^2$, $\langle Z,h\rangle$ denotes the convergent Gaussian linear functional.

Here are explicit choices of cutoff and patches, to fix their quantitative properties. Take an even integer $P>4/\alpha$ and use the seminorm

$$
\mathcal N(Z)^P=\sum_{n,k} Q^{\alpha P/2}\langle k\rangle^{6P}
\int_{\mathbb T^2}|F_{n,k}(Z)|^P\,d\sigma.
$$

It is finite almost surely by the variance estimate in Section 14. The trigonometric polynomial bound
$\|F_{n,k}\|_\infty\le C (Q+|k|)^{2/P}\|F_{n,k}\|_P$
follows by integrating over a disk about a maximum using Bernstein's inequality. Summing gives $\|\sum_{n,k} F_{n,k}\|_\infty\le C\mathcal N(Z)$. By (14.2), $\mathcal N(h)\le C_0\|h\|_2$.

Choose $R$ with $\mathbb P(\mathcal N<R)>0$. Use $G(Z)=\chi(\mathcal N(Z)^P)$ with $\chi(s)=\exp(-1/(R^P-s))$ for $s<R^P$ and zero otherwise. For $0\le j\le m$, derivatives of $G$ along any $j$ unit displacements have absolute value bounded by

$$
(Cm)^{3m}\mathbf 1_{\{\mathcal N\le R\}} .
\tag{19.3}
$$

Indeed $|\chi^{(j)}|\le C^{j+1}(j!)^2$ by Cauchy's estimate on the circle of radius $(R^P-s)/2$ about $s<R^P$, using the exponential decay there. The inner map is a degree-$P$ polynomial in any finite family of displacements, with derivatives of positive order bounded by $C^j$ on $\{\mathcal N\le R\}$ by Hölder's inequality. The chain rule sums over at most $j^j$ partitions for $j\ge1$.

Write $W(t,r)=U_\lambda(t,r+\lambda t)$. Use rectangles $I\times J$ of side lengths at most $1/4$ partitioning $[0,2\pi]^2$ in these coordinates. Choose $M$ and the intervals $I$ so that on $\{\mathcal N\le R+C_0+1\}$ one component $X$ of $W$ in a fixed orthonormal basis with all three basis vectors having nonzero third component satisfies $|\partial_t X|\ge1$ throughout each rectangle, with fixed sign and coordinate on that rectangle. Indeed the velocity from $\cos a$ is $\operatorname{Re}(i v(1)e^{it})$, which never vanishes since the first two entries of $v(1)$ have nonreal ratio. The remaining velocity is bounded by the equation and the seminorm estimate. Compactness gives the finite partition for large $M$. Write $Y$ for the remaining two coordinates. This choice works for every $\lambda\in E$.

## 19.2 · The cost of moving one evaluation

For $0<s\le1$ write

$$
L(s)=1+\frac{\log(1/s)}{4B},\qquad A(s)=s^{-1/2}L(s)^{-B}.
$$

The function $A(s)$ increases as $s$ decreases. Given $r_0\in J$, $t_0\in I$ and a unit coordinate vector in state space, there is a displacement $h(t_0)$ producing that vector at $(t_0,r_0)$ and zero at all $(t,r)$ in the rectangle with $|r-r_0|\ge s$. Moreover

$$
h(t_0)=C A(s)\sum_{a=0}^2 t_0^a H_a,\qquad \|H_a\|_2\le1 ,
\tag{19.4}
$$

where the $H_a$ are independent of all evaluation times.

Here are details. Use a smooth real bump $F$ supported in $(-1/2,1/2)$ with $F(0)=1$ and integral zero. Periodize $F((r-r_0)/s)$ with period $\pi/2$. Its series is $\operatorname{Re}\sum_{l\ge1} c_l e^{4ilr}$ with $|c_l|\le C s(1+ls)^{-4}$. The short interval $J$ precludes any unwanted translated copy. For a quadratic $P_0$ in $t-t_0$ the state jet is

$$
\left(P_0,\ \frac{P_0'+1.12P_0}{1.4},\
\frac{P_0''+2.12P_0'-0.28P_0}{1.4}\right).
$$

Choose its three coefficients by the invertible triangular system at $t=t_0$ to give the desired vector. For each $l$ choose $p$ with $|\xi|=|p+4l\lambda|\le1/2$. On a lift containing $I$ take a smooth cutoff equal to one near $I$ and supported in an interval of length less than $2\pi$. Let $u_k$ be the Fourier coefficients of the periodic extension of the cutoff times $e^{-i\xi t}P_0(t)$. These coefficients are quadratic polynomials in $t_0$ with coefficients uniformly rapidly decreasing in $k$. For the chosen labels take complex increments

$$
\frac{c_l\langle k\rangle^{10}D(i(k+\xi))}{1.4\,b_{1n}}\,u_k .
$$

Equation (4.3) yields the indicated jet times the periodized bump on the whole rectangle. The squared norm of each polynomial coefficient of the displacement is at most

$$
C\sum_{n\ge0} s^2 Q^3 (1+n)^{-2B}(1+Qs)^{-8}
\ \le\ C A(s)^2.
$$

For the last inequality split at $n_0=\lfloor\log_2(1/s)\rfloor$. The ratios of the logarithmic weights to the one at $n_0$ are bounded by $(1+|n-n_0|)^{2B}$, dominated in the sum by the geometric factors on either side. This proves (19.4).

The refinement for preserving all clocks in Section 14 is available here too. If the desired shift is perpendicular to the clock vector $w$, one may instead take $H$ solving $w\cdot\mathcal J H=0$ on $I$, with $\mathcal J$ the displayed jet operator. The coefficient of $H''$ is $w_3/1.4\ne0$, so the prescribed initial jet is consistent and the solution and its derivatives have uniform bounds on the chosen compact lift. This gives the same norm bound $C A(s)$ and preserves the clock throughout the rectangle. Below we integrate observations in reverse order, so the quadratic construction alone suffices and retains the convenient polynomial dependence on $t_0$.

## 19.3 · Integrating the clocks one at a time

Fix $m\ge2$ and $r_1<\cdots<r_m$ in $J$. Put

$$
d_1=1,\quad d_i=r_i-r_{i-1}\ (i\ge2),\qquad
\delta_i=\min_{j\ne i}|r_i-r_j|.
$$

Write $W_i=W(t_i,r_i)$. For nonnegative smooth compactly supported kernels $K_i$ on $\mathbb R^3$ of integral one and a subset $T\subset\{1,\ldots,m\}$ differentiate $K_i$ once in an arbitrary unit coordinate direction for each $i\in T$. Denote the resulting factors by $K_i^*$, with $K_i^*=K_i$ for $i\notin T$. We claim

$$
\int_{I^m}\left|\mathbb E\left[G\prod_i K_i^*(W_i)\right]\right|\,dt
\ \le\ (Cm)^{20m}
\prod_i A(d_i)^2 \prod_{i\in T} A(\delta_i).
\tag{19.5}
$$

**Removing the derivatives.** For $i\in T$ use (19.4) with $s=\delta_i$. The corresponding displacement acts on the $i$-th evaluation alone. Gaussian integration by parts moves all derivatives from the kernels to the cutoff and Gaussian density. This is finite-dimensional integration by parts in the span of the chosen displacements, conditioning on its orthogonal complement. Each normalized displacement $h_i/(CA(\delta_i))$ has bounded norm and is a polynomial in $t_i$ with coefficients $H_{ia}$. Write

$$
D_*(Z)=\prod_{i\in T}\left(1+\sum_{a=0}^2|\langle Z,H_{ia}\rangle|\right).
$$

After extracting $\prod_{i\in T} A(\delta_i)$, the absolute expectation on the left of (19.5) is bounded by

$$
(Cm)^{5m}\mathbb E\left[\mathbf 1_{\{\mathcal N\le R\}}D_*(Z)
\prod_i K_i(W_i)\right].
\tag{19.6}
$$

Indeed each adjoint derivative is multiplication by a Gaussian linear functional minus differentiation. Derivatives hitting a previous linear factor give a bounded inner product. At most $(m+2)^m$ terms result, bounded using (19.3) and the displayed product. Crucially $D_*$ is independent of every $t_i$. Hölder's inequality and Gaussian moments give $\mathbb E D_*\le(C\sqrt m)^m$.

**Removing the last observation.** Suppose indices $1,\ldots,i$ remain and the cutoff radius is $R_i=R+(m-i)C_0/m$. For fixed times project the two centered Gaussian coordinates of $Y_i$ orthogonally away from the linear span of the preceding full observations $W_1,\ldots,W_{i-1}$ and $X_i$, with means subtracted. These residuals have a covariance matrix with smallest eigenvalue at least $c A(d_i)^{-2}$. Indeed (19.4) with $s=d_i$ realizes any unit direction in $Y_i$ at cost $C A(d_i)$ while preserving these earlier observations and $X_i$. Cauchy–Schwarz against the corresponding residual proves the lower bound. Only previously retained observations occur in this projection.

Condition on all Gaussian directions except an orthonormal basis of this two-dimensional residual span. The two remaining standard normals form $v\in\mathbb R^2$. Then $Y_i=y_0+Lv$ with $|\det L|^{-1}\le C A(d_i)^2$, while $X_i$ and earlier observations are fixed. Let $\phi$ be the standard two-dimensional Gaussian density. At any $v$ with $\mathcal N(Z)\le R_i$, all $v'=v+w$ satisfying $|w|\le 1/m$, $w\cdot v\le0$ obey

$$
\mathcal N(Z')\le R_i+C_0/m,\qquad
\phi(v')\ge e^{-1/2}\phi(v),\qquad
D_*(Z')\ge e^{-3}D_*(Z).
$$

Here $Z'$ changes only those two coordinates. Each of the at most $m$ factors of $D_*$ changes by at most $3/m$ and is at least one, giving the last inequality. Integrating over this half disk, of area at least $\pi/(2m^2)$, proves

$$
\phi(v)\mathbf 1_{\{\mathcal N\le R_i\}}D_*(Z)
\le C m^2\,
\mathbb E_v\!\left[\mathbf 1_{\{\mathcal N\le R_i+C_0/m\}}D_*(Z)\right].
$$

The right side averages the two remaining normals with all other directions fixed. Multiplying by $K_i(X_i,y_0+Lv)$ and integrating in $v$ now costs at most

$$
C m^2 A(d_i)^2\,\overline K_i(X_i),
\qquad
\overline K_i(x)=\int_{\mathbb R^2} K_i(x,y)\,dy ,
$$

times the enlarged weighted expectation. Restore the full expectation. The choice of residual plane may depend on all retained times, but the enlarged weight and the earlier factors inside this full expectation have no dependence on $t_i$. On the enlarged event, pathwise monotonicity gives

$$
\int_I\overline K_i(X(t_i,r_i))\,dt_i\le1 .
$$

This removes the last observation. Repeating down to $i=1$ costs $(Cm^2)^m\prod_i A(d_i)^2$ and enlarges the cutoff by at most $C_0$ in all. Combining this with (19.6) and the bound on $\mathbb E D_*$ proves (19.5). In particular no control of a residual conditional on **future** clocks is required.

## 19.4 · Convergence simultaneously at the critical dimension

Let $\psi$ be a nonnegative smooth kernel supported in the unit ball with integral one. Write $\psi_h(z)=h^{-3}\psi(z/h)$, $\mu_\lambda$ for the image of normalized phase area, and $p_h(\lambda,z)=(\psi_h*\mu_\lambda)(z)$. For $h=2^{-j}$ and even $m\ge2$ we have

$$
\mathbb E\left[G|p_h(\lambda,z)-p_{h/2}(\lambda,z)|^m\right]
\le (Cm)^{25m}(1+j)^{-Bm/2}.
\tag{19.7}
$$

To see this, treat one rectangle at a time, absorbing their finite number in $C^m$. Expand the even power and integrate first over ordered $r_i$, at cost $m!$ by symmetry. For fixed $r_i$ apply the triangle inequality to the kernel difference at indices where $h A(\delta_i)>1$. At every other index use the identity

$$
\psi_h-\psi_{h/2}=(\psi_h-\psi_h*\psi_{h/2})+(\psi_{h/2}*\psi_h-\psi_{h/2}).
$$

Each parenthesis is an average of a translated kernel difference over displacements of length at most $h$. Apply the fundamental theorem of calculus once to that difference, giving a sum of first derivatives of translated nonnegative unit-mass kernels with total coefficient bounded by $C h$. Thus (19.5) leaves the integral of

$$
\prod_i A(d_i)^2\prod_i\min\{1,h A(\delta_i)\}
$$

up to the factors just counted.

Each $d_i$ with $i\ge2$ occurs at most twice as a selected nearest gap. Consequently

$$
\begin{aligned}
\prod_i A(d_i)^2\prod_i \min\{1,h A(\delta_i)\}
&\le
\prod_{i=2}^m d_i^{-1} L(d_i)^{-B}
\prod_i L(\delta_i)^{-B/2}\min\{1,h A(\delta_i)\}.
\end{aligned}
$$

If $\delta_i\le h$, the logarithmic factor in the second product is at most $C(1+j)^{-B/2}$. Otherwise $h A(\delta_i)\le\sqrt h$, also at most $C(1+j)^{-B/2}$. Each remaining gap integral is bounded by $\int_0^1 s^{-1}L(s)^{-B}\,ds<\infty$. This proves (19.7).

Take $m=2j$ and work under the probability law with density $G/\mathbb E G$. At each fixed slope and state, Markov's inequality at threshold $(1+j)^{-3}$ has right side at most
$C(Cm)^{25m}(1+j)^{-(B/2-3)m}$.
The estimate is summable even after multiplication by $\exp(C'j)$ for any fixed $C'$. On the support of $G$ all state images lie in a fixed cube. For each $j$ cover this cube enlarged by one with a mesh of width $h^6$, and $E$ by a net of width $h^{6/\alpha}$ centered in $E$. There are at most $\exp(C'j)$ pairs. By Borel–Cantelli the threshold holds simultaneously on these nets for all sufficiently large $j$. For any realization with $f\in C^\alpha$, the convolution and the kernel gradient give

$$
|p_h(\lambda,z)-p_h(\lambda',z')|
\le C_f h^{-4}(|z-z'|+|\lambda-\lambda'|^\alpha).
$$

The same bound with a fixed factor holds at scale $h/2$. Interpolation from the nets adds only $O_f(h^2)$, so the dyadic sequence converges uniformly to a jointly continuous density by the approximate identity property. The support at each slope is exactly $S_\lambda$ since Haar area has full support and the response is continuous. It is the closure of the positive-density set. The regularity and rank conclusions of Section 14 hold under the weighted law by absolute continuity. Rescale the resulting single input as in [Section 1](01-system.md) to finish the proof. ∎

---

[← Collapse to a curve](18-rigidity.md) · [Article contents](README.md) · [Velocity samples →](20-velocity.md)
