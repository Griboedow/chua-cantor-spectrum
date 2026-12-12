# 20. Where the missing dimension goes

[Article contents](README.md) · Section 20 of 25

The state in two of the published Chua experiments has dimension $2$. Add the time derivative of one driven coordinate and the dimension becomes $7/3$. Add both and it becomes $8/3$. A finite difference with **any fixed positive step** brings it back to $2$. We determine what a measurement at resolution $\varepsilon$ sees throughout this transition.

There is also a way to get exactly $5/2$ with just three recorded numbers. It uses two readings of the same velocity. Changing their separation from one tenth to one ninth of a clock turn changes the dimension. For a residual set of separations the box dimension does not exist.

## 20.1 · The experiment

We use Examples 1 and 3 of Anikushin, Reitmann and Romanov [[1, Sections 5.1 and 5.3](07-references.md#ref-1)], including the original ratio $\varphi=(1+\sqrt5)/2$. Fix any irrational $\lambda$, put $\theta=(a,b)$ in radians and $\theta_t=\theta+t(1,\lambda)$ modulo $2\pi$. The inputs are

$$
\begin{aligned}
w(v)&=\sum_{k\ge1}10^{-2k/3}\cos(10^k v),\qquad
q(a)=1\ \text{or}\ \sin a,\\
F(a,b)&=\left(0,\frac{w(a)}7+\frac{\cos b}{25},
                       \frac{q(a)w(b)}7\right).
\end{aligned}
$$

By [Theorem 6.1](06-audit.md#thm-published-audit), the steady state $u(t)=U(\theta_t)=(x(t),y(t),z(t))$ and the solution from zero stay in the central region. There $\dot u=Bu+F(\theta_t)$ with the [matrix of Section 1](01-system.md#eq-chua). The phase map $U$ is $C^1$.

Write $V_0(t)=\dot u(t)$ and $V_h(t)=(u(t+h)-u(t))/h$ for $h>0$. Keep the state and, for each $j$ in a subset $J$ of $\{y,z\}$, record the $j$ component of $V_{h_j}$ with an independently chosen $h_j\ge0$. We may also record the $x$ component with any such step. Let $S_{\mathbf h,J}$ be the closure of these joint observations for $t\ge0$. No phases are included. Write $N_\varepsilon$ for the least number of radius $\varepsilon$ balls in a cover.

<a id="thm-velocity"></a>

### Theorem 20.1 · Dimension and the joint limit

For either initial condition above and every initial phase, Hausdorff, packing, lower box and upper box dimensions of $S_{\mathbf h,J}$ all equal

$$
2+\frac13\,\#\{j\in J:h_j=0\}.
\tag{20.1}
$$

There exist $h_*,\varepsilon_*>0$ such that, uniformly for $0\le h_j\le h_*$ and $0<\varepsilon\le\varepsilon_*$,

$$
N_\varepsilon(S_{\mathbf h,J})\asymp
\varepsilon^{-2}\prod_{j\in J}\max\{\varepsilon,h_j\}^{-1/3}.
\tag{20.2}
$$

The constants can depend on $\lambda$ and the example. All conclusions still hold if we keep any two of the three state coordinates. At a fixed ratio one can equivalently replace $h_z$ by $|\lambda|h_z$ in (20.2).

| Extra observations | Dimension | Factor multiplying $\varepsilon^{-2}$ at a common small step $h$ |
|---|---:|---:|
| None or $V_{h,x}$ | $2$ | $1$ |
| $V_{h,y}$ or $V_{h,z}$ | $7/3$ at $h=0$, otherwise $2$ | $\max\{\varepsilon,h\}^{-1/3}$ |
| $V_{h,y}$ and $V_{h,z}$ | $8/3$ at $h=0$, otherwise $2$ | $\max\{\varepsilon,h\}^{-2/3}$ |

For the last row, along $h=\varepsilon^\rho$ with $\rho>0$ the limit of $\log N_\varepsilon/\log(1/\varepsilon)$ is $2+(2/3)\min\{\rho,1\}$. In particular $\rho=3/4$ gives $5/2$. This limit concerns a changing observable. The fit near $2.51$ in [[1, Fig. 7](07-references.md#ref-1)] concerned the state alone, as discussed in [Section 6.1](06-audit.md). An unscaled pair $(u(t),u(t+h))$ also has covering counts of order $\varepsilon^{-2}$ uniformly in $h\ge0$, by the uniform Lipschitz bound in phase and the projection to the first state.

## 20.2 · Recovering the two rough graphs from the readings

Work first with the steady solution. Its observation closure equals the image of the phase torus, by continuity and density of each forward phase orbit. There is a closed rectangle $I_a\times I_b$ of positive side lengths in a phase chart on which the chosen pair of state coordinates is bi-Lipschitz and $|q(a)|$ is bounded below by a positive constant. Indeed the rank calculation in [Section 6](06-audit.md) works for each pair. The coefficient at $(10,1)$ of its Jacobian determinant is $-10$ times the two-row minor of the response modes $(10,0),(0,1)$. These two modes are nonzero multiples of $(i\Omega I-B)^{-1}e_2$ at $\Omega=10,\lambda$, respectively. All entries are nonzero. The ratios of second to first, third to second and third to first are

$$
\frac{i\Omega+1.12}{1.4},\qquad
\frac{-2.2}{i\Omega+4.8},\qquad
-\frac{2.2}{1.4}\frac{i\Omega+1.12}{i\Omega+4.8}.
$$

Each takes distinct values at $10$ and $\lambda$. Thus the determinant is nonzero somewhere. Shrink the inverse function chart and avoid the zeros of $q$.

Define the averages

$$
W_\tau(v)=\int_0^1 w(v+\tau r)\,dr,\qquad
\overline U_h(\theta)=\int_0^1 U(\theta_{hr})\,dr.
$$

Writing the observations at time zero as functions of phase gives

$$
\begin{aligned}
V_{h,x}&=(B\overline U_h)_1,\\
V_{h,y}&=(B\overline U_h)_2+\tfrac17 W_h(a)
                    +\tfrac1{25}\int_0^1\cos(b+\lambda hr)\,dr,\\
V_{h,z}&=(B\overline U_h)_3+\tfrac17\big(q(a)W_{\lambda h}(b)+R_h(a,b)\big),\\
R_h(a,b)&=\int_0^1(q(a+hr)-q(a))w(b+\lambda hr)\,dr .
\end{aligned}
\tag{20.3}
$$

The remainder is uniformly Lipschitz in phase. Its $a$ derivative is bounded directly. For $h>0$, substitution $v=b+\lambda t$ in the integral over $0\le t\le h$ gives

$$
\partial_b R_h=
\frac{(q(a+h)-q(a))w(b+\lambda h)-
\int_0^h q'(a+t)w(b+\lambda t)\,dt}{\lambda h}.
$$

The numerator is $O(h)$ and $R_0=0$. All other terms outside the two $W$ terms in (20.3) have uniformly bounded phase derivatives.

Consequently the observation set is a Lipschitz image of the product of two graphs

$$
(a,W_{h_y}(a))\quad\text{and}\quad(b,W_{\lambda h_z}(b)),
\tag{20.4}
$$

over full periods, replacing any unrecorded graph by its base interval. The constants are uniform in the steps. On the rectangle just chosen the map has a uniformly Lipschitz inverse. Recover $(a,b)$ from the state pair, subtract the Lipschitz terms in (20.3), then divide by $q$ in the third channel. All graph heights are uniformly bounded. This proves upper bounds using full periods and lower bounds using any such rectangle.

## 20.3 · A uniform estimate on every interval

Let $I$ be a fixed closed interval of positive length. For both $\varepsilon>0$ and $|\tau|$ sufficiently small, including $\tau=0$, we claim

$$
N_\varepsilon\big(\operatorname{graph}(W_\tau|_I)\big)
\asymp_I \varepsilon^{-1} L^{-1/3},
\qquad L=\max\{\varepsilon,|\tau|\}.
\tag{20.5}
$$

First, $w$ is $2/3$-Hölder. At separation $\delta$, the frequencies $10^k\le1/\delta$ contribute at most $\delta\sum 10^{k/3}$ and the higher ones at most $2\sum 10^{-2k/3}$, both $O(\delta^{2/3})$. Averages inherit this bound. For $\tau\ne0$,

$$
W'_\tau(v)=\frac{w(v+\tau)-w(v)}{\tau},
\qquad \|W'_\tau\|_\infty\le C|\tau|^{-1/3}.
$$

Partition $I$ into bins $K$ of length $\varepsilon$, allowing a shorter last bin. Put $A=\sum_K\operatorname{osc}_K W_\tau$. The two estimates give $A\le C_I L^{-1/3}$. By continuity the covering count is comparable to $\varepsilon^{-1}(1+A)$. Indeed a bin can be covered in $O(1+\operatorname{osc}_K W_\tau/\varepsilon)$ balls. Conversely each ball meets boundedly many bins, covers vertical length at most $2\varepsilon$ in each and covers horizontal length at most $2\varepsilon$.

To prevent cancellation under averaging, choose a frequency $N=10^k$ with $1/10<NL\le1$ and put $\ell=\pi/N$. Fix a nonnegative smooth function $\psi$ of integral one compactly supported in the interior of $I$. For small enough $L$ the translate of its support by $\ell$ also lies in $I$. Consider

$$
T=\int \psi(v)e^{-iNv}\big(W_\tau(v+\ell)-W_\tau(v)\big)\,dv .
$$

The positive harmonic $N$ contributes exactly

$$
-N^{-2/3}\int_0^1 e^{iN\tau r}\,dr .
$$

Its modulus is at least $(\cos 1)N^{-2/3}$. Every other signed frequency differs from $N$ by at least $0.9N$. Twice integrating the test function by parts and summing the absolutely summable coefficients bounds the total remaining contribution by $C_\psi N^{-2}$, uniformly in $\tau$. Hence $|T|\ge cN^{-2/3}$.

For each $v$, telescope across all bins met by $[v,v+\ell]$. Any one bin is used for a set of $v$ of length at most $\ell+\varepsilon$. Thus

$$
cN^{-2/3}\le |T|\le\|\psi\|_\infty(\ell+\varepsilon) A .
$$

As $\varepsilon\le 1/N$, this gives $A\ge c_I N^{1/3}\asymp_I L^{-1/3}$, proving (20.5). In particular the bound survives steps for which some higher harmonics vanish exactly.

Covering counts multiply up to fixed scale changes for Cartesian products. For the upper bound take products of covers, and for the lower bound take products of maximal $3\varepsilon$-separated sets. Fixed radius factors cost bounded factors in Euclidean space by subdivision. Applying (20.5) on both sides of the comparison (20.4) proves (20.2) for the steady response.

## 20.4 · Hausdorff dimension and initial conditions

For $\tau\ne0$ the graph of $W_\tau$ has dimension one by the derivative formula. For $\tau=0$ we use Weixiao Shen's [Main Theorem on the classical Weierstrass function](https://arxiv.org/abs/1505.03986). With integer base $10$ and multiplier $c=10^{-2/3}\in(1/10,1)$ the Hausdorff dimension is $2+\log_{10}c=4/3$. Changing the horizontal coordinate by $2\pi$ and omitting the initial cosine are bi-Lipschitz transformations of the graph. Every positive-length interval contains a cell $[2\pi m/10^n,2\pi(m+1)/10^n]$. On this cell the first $n$ terms are smooth and the remaining tail is $c^n w(10^n v)$. Thus the lower bound holds on every such interval. Equation (20.5) gives the matching upper box dimension.

For each factor on the rank rectangle take a Frostman probability with exponent arbitrarily close to its Hausdorff dimension from below. A ball in the product projects into balls of the same radius, so the product probability satisfies the Frostman bound with the sum of exponents. The inverse in Section 20.2 transfers this lower bound to the readings. The product upper box bound gives (20.1), including arbitrary fixed positive steps, and squeezes packing dimension to the same value.

For the trajectory from zero the state difference from the steady trajectory is $e^{Bt}d$ for a fixed vector $d$. For each velocity reading the corresponding difference is a component of

$$
\int_0^1 B e^{B(t+hr)}d\,dr .
$$

This decays exponentially uniformly in $h\ge0$. Every steady observation is a limit point of the zero-start record. The tail after time $C\log(1/\varepsilon)$ lies within $\varepsilon$ of the steady set. On the earlier segment the observation is uniformly $2/3$-Hölder in time for time increments of at most one. Indeed $\dot u=Bu+F$ has that regularity by the bounded state speed and the estimate on $w$, and averages preserve it. Hence this segment costs at most $O(\varepsilon^{-3/2}\log(1/\varepsilon))$ additional balls, smaller than the cost of the state alone. This proves both formulas for the zero start. The same argument applies to a fixed finite list of forward time shifts of these readings. ∎

In particular $\|V_h-V_0\|_\infty=O(h^{2/3})$ by time averaging. Dimension jumps even under this uniform convergence. The location of the crossover in (20.2) follows from the oscillation calculation, which gives more information than the uniform error bound.

## 20.5 · Two velocity samples and the arithmetic of their separation

Keep any two state coordinates or the full state. For a nonempty $J\subseteq\{y,z\}$, record for each $j\in J$ the pair

$$
\big(\dot u_j(t),\dot u_j(t+\Delta_j)\big),\qquad
\Delta_y=2\pi s,\qquad \Delta_z=2\pi s/|\lambda|,\qquad s>0.
$$

Thus $s$ counts turns of the respective input clock. If both pairs are recorded their time separations are different. Denote the closure by $E_s$, put $r=\#J$, and set

$$
d_-=2+\frac r3,\qquad d_+=2+\frac r2.
$$

<a id="thm-velocity-lags"></a>

### Theorem 20.2 · Two dense classes and a residual set

For both examples and either initial condition, the following conclusions hold.

| Clock separation $s$ | Hausdorff and lower box | Packing and upper box |
|---|---:|---:|
| $10^n s\in\mathbb Z$ for some $n\ge0$ | $d_-$ | $d_-$ |
| All other positive rationals | $d_+$ | $d_+$ |
| A residual set of positive reals | $d_-$ | $d_+$ |

Here residual means containing a countable intersection of dense open sets. We make no assertion about Lebesgue-typical irrational separations. For every $s$ the four dimensions lie in $[d_-,d_+]$.

**Proof.** By the last paragraph of the proof of Theorem 20.1 it suffices to work on the steady torus. As in (20.3), the comparison now uses a graph

$$
v\longmapsto (v,w(v),w(v+\sigma 2\pi s))
\tag{20.6}
$$

for each selected clock, with $\sigma=1$ for $a$ and $\sigma=\operatorname{sign}(\lambda)$ for $b$. The other factor, if unselected, is an interval. The terms involving the state at shifted phases and the extra cosine are Lipschitz. In the $z$ pair the two multipliers are $q(a)$ and $q(a+\Delta_z)$. On any open subrectangle of the rank chart one can find a smaller closed rectangle with positive side lengths on which both are bounded away from zero. The same subtraction and division as before give the inverse there.

Projection to the current readings gives the lower bound $d_-$ by Theorem 20.1. Each curve (20.6) is $2/3$-Hölder and has upper box dimension at most $3/2$, by covering the parameter interval with pieces of length comparable to $\varepsilon^{3/2}$. This gives $d_+$. If $10^ns$ is integral, $w(v+\sigma 2\pi s)-w(v)$ is a trigonometric polynomial, so the doubled graph is bi-Lipschitz equivalent to the single graph. This proves the first row.

### Nonterminating rationals

Suppose now that $s$ is rational and has no terminating decimal expansion. The sequence $10^ks$ modulo one is eventually periodic. Let $k_0\ge1$ start a periodic tail of period $p$. None of its terms can equal $0$ or $1/2$ modulo one, since either would force eventual termination. Set $M=10^p$, $\gamma=c^p=M^{-2/3}$ and $t=10^{k_0}v/(2\pi)$. Removing finitely many smooth terms leaves the two heights of (20.6) in the form $c^{k_0}H(t)$, where

$$
\begin{aligned}
H(t)&=\sum_{n\ge0}\gamma^n\Phi(M^nt),\\
\Phi(t)&=\sum_{\ell=0}^{p-1} c^\ell
\begin{pmatrix}
\cos(2\pi10^\ell t)\\
\cos(2\pi10^\ell t+2\pi\sigma10^{k_0+\ell}s)
\end{pmatrix}.
\end{aligned}
$$

The generator is real analytic and one-periodic. For any nonzero real pair $(A,C)$ the Fourier coefficient of $A H_1+C H_2$ at $M^n$ is

$$
\frac{\gamma^n}{2}\big(A+C e^{2\pi i\sigma 10^{k_0}s}\big).
$$

Indeed $pn$ has a unique representation $pm+\ell$ with $0\le\ell<p$. The parenthesis is nonzero because the exponential is nonreal. These coefficients are not $O(M^{-n})$, as they would be for a Lipschitz periodic function by integration by parts. Hence no nonzero linear projection of $H$ to a line is Lipschitz.

Apply Haojie Ren and Weixiao Shen, [*The high-dimensional Weierstrass functions*, Main Theorem 1](https://arxiv.org/abs/2404.06778), with integer base $M$, multiplier $\gamma\in(1/M,1)$, target dimension two and their Lipschitz subspace dimension zero. The graph has Hausdorff and box dimensions

$$
\min\left\{\frac{\log M}{\log(1/\gamma)},\
                 1+2(1+\log_M\gamma)\right\}
=\min\{3/2,5/3\}=3/2.
$$

Every interval contains a full $M$-adic cell in the $t$ coordinate, on which a smooth prefix and a scaled copy of $H$ give the same dimension. The product lower bound on rectangles follows as in Section 20.4. This proves the second row, including its local version on every nondegenerate closed subrectangle of the rank chart.

### Separations with incompatible subsequences

Write $E_s(K)$ for the steady observation image of a compact phase set $K$. It varies continuously in the Hausdorff metric by joint continuity on compact parameter intervals.

For each rational $u>d_-$ and integer $m\ge1$ consider the set of $s$ for which at some $0<\varepsilon<1/m$ the full steady image admits a cover by fewer than $\varepsilon^{-u}$ open balls of radius $\varepsilon$. It is open by compactness, and dense by the terminating rational case. For each rational $0<v<d_+$, integer $m\ge1$ and closed rectangle $K$ with rational endpoints and nonempty interior inside the rank chart, consider the set of $s$ for which at some such scale $E_s(K)$ contains more than $\varepsilon^{-v}$ points at pairwise distances strictly greater than $2\varepsilon$. This too is open, by keeping the witnessing phases fixed. It is dense by the local nonterminating rational case and the covering property of a maximal separated set.

Intersect these countably many open dense sets. The lower box dimension of the whole steady image is at most $d_-$, and the upper box dimension of each $E_s(K)$ is at least $d_+$. The universal bounds now give the two box dimensions and the Hausdorff dimension.

For packing dimension use the countable-cover characterization by upper box dimension. In any countable cover of one $E_s(K)$, restrict the pieces to that compact set and take closures, which preserve upper box dimension. Their preimages cover $K$ by closed sets. By the Baire category theorem one preimage contains a smaller rational rectangle of positive side lengths. Thus some closed piece has upper box dimension at least $d_+$. This proves the packing lower bound and completes the proof. ∎

## 20.6 · Three output coordinates

<a id="cor-three-velocity"></a>

### Corollary 20.3 · Exact dimension $5/2$ with a specified sensor

Consider just

$$
\big(x(t),\dot y(t),\dot y(t+2\pi s)\big).
\tag{20.7}
$$

For every positive rational $s$ all four dimensions of the closure equal $7/3$ if $s$ has a terminating decimal expansion and $5/2$ otherwise. This includes $s=1/10$ and $s=1/9$ respectively. For nonterminating rational $s$, the four velocities from the two clocks of Section 20.5, with no state retained, have dimension $3$. For a residual set of $s$ the triple (20.7) has lower box dimension at most $7/3$ and upper box dimension $5/2$.

We prove the assertions for the steady image. The transient argument in Section 20.4 transfers them to the zero start, since all the exponents here exceed $3/2$.

### A projection estimate at the Hölder bound

Suppose $f$ is $\alpha$-Hölder on a compact subset of $\mathbb R^d$, with $0<\alpha<1$ and values in a Euclidean space. If the graph has Hausdorff dimension $D>d$, then

$$
\dim_{\rm H}\operatorname{image}(f)\ \ge\ \frac{D-d}{1-\alpha}.
\tag{20.8}
$$

In particular if $D=d/\alpha$ the image has the same dimension, by the Hölder upper bound.

Here is a proof to handle the specific projection that discards the parameter. Take a Frostman probability $\mu$ of exponent $p\in(d,D)$ on the graph. Write $\nu$ for its output marginal. At a random graph point let $X_n,Y_n$ be its input and output half-open dyadic cubes of side $2^{-n}$. Put $m=\lfloor\alpha n\rfloor$. For any $\delta>0$, almost surely for all large $n$ we have

$$
\mu(X_n\times Y_m)\ge 2^{-(d+\delta)n},\qquad
\frac{\mu(X_n\times Y_n)}{\nu(Y_n)}
\ge 2^{-\delta n}\frac{\mu(X_n\times Y_m)}{\nu(Y_m)} .
$$

Indeed each of $O(2^{dn})$ possible input cubes meets the graph over only boundedly many output cubes at level $m$ by Hölder continuity. Thus the first failure probability is $O(2^{-\delta n})$. For the second, fix $Y_n$ of positive mass and sum the failed conditional probabilities over input cubes. They sum to at most $2^{-\delta n}$ since the conditional probabilities given its ancestor $Y_m$ sum to one. Apply Borel–Cantelli.

The numerator on the left of the second inequality is at most $C 2^{-pn}$ by the Frostman bound. Hence

$$
\nu(Y_n)\le C 2^{-(p-d-2\delta)n}\nu(Y_m).
$$

Iterating along the ancestors, or taking the lower limit of $-n^{-1}\log_2\nu(Y_n)$, gives lower dyadic local dimension at least $(p-d-2\delta)/(1-\alpha)$ almost surely. For any smaller exponent one can restrict to a positive-mass subset with the dyadic mass bound uniform above some level. A ball meets boundedly many cubes at the comparable level, so the restricted measure gives the Hausdorff lower bound. Let $\delta\downarrow0$ and $p\uparrow D$ to obtain (20.8).

### Nonterminating rational separations

Choose a chart with local coordinates $(x,a)$, possible because $U_x$ has a nonzero Fourier coefficient at $(0,1)$. Fix $x$ in a nontrivial interval inside a closed coordinate rectangle there. As $a$ varies along this slice, the two velocities in (20.7) are the two heights of (20.6) divided by seven plus $C^1$ terms. Their joint graph over $a$ has Hausdorff dimension $3/2$ by Section 20.5 and bi-Lipschitz subtraction. They are $2/3$-Hölder. By (20.8) their range in this slice has dimension $3/2$.

Thus (20.7) has Hausdorff dimension at least $1+3/2$ by slicing. Explicitly, if the full set had zero $(1+u)$-dimensional Hausdorff measure with $0<u<3/2$, covers by balls of radii tending uniformly to zero with sums of radii to power $1+u$ less than $2^{-n}$ would induce covers of almost every slice with sums of radii to power $u$ tending to zero. This follows by integrating in $x$ and summing in $n$. It contradicts the interval of slices just obtained. The upper bound follows from Theorem 20.2.

For all four velocities jointly, use both phases as the input in (20.8). On the rank rectangle avoiding the zeros of the two multipliers, the velocity graph over the phases is bi-Lipschitz equivalent to the product of two graphs (20.6), by the same subtraction and division as in Section 20.5. It has Hausdorff dimension $3$. Equation (20.8) with $d=2$, $\alpha=2/3$ now gives image dimension at least $3$, and the Hölder upper box bound gives equality.

### Terminating separations

Write $g=\dot y(t+2\pi s)-\dot y(t)$ in phase coordinates. This is $C^1$, since the two $w$ terms cancel except for a finite sum. Choose $N=10^k\ge10$ with $Ns$ integral. The Fourier coefficient of $g$ at $(N,0)$ vanishes. At $(0,1)$ it is

$$
i\lambda\big(e^{2\pi i\lambda s}-1\big)\widehat U_y(0,1)\ne0
$$

by irrationality. Since $\widehat U_x(N,0)\ne0$, the same Jacobian test as in Section 20.2 gives a rank chart for $(x,g)$ at the mode $(N,1)$. Indeed a mode with first entry $\pm1$ from the modulated input cannot combine with another supported mode to give first entry $N$. The only remaining split with second entry summing to one uses $(N,0)$ and $(0,1)$. On this chart the triple (20.7) recovers the phases by a Lipschitz map from $(x,g)$, then $w(a)$ from $\dot y$. The lower bound is $1+4/3$ as in Section 20.4. Theorem 20.2 supplies the upper bound.

Finally, apply the open-cover and separated-set argument of Section 20.5 to the steady triple itself, using just the full torus. The two dense rational classes give the asserted residual bounds, since the upper box dimension never exceeds $5/2$ by projection from Theorem 20.2. ∎

## 20.7 · What a single channel shows

Two common plots can be described without any linear combinations. For either initial condition and every initial phase the following hold.

* On any fixed compact time interval of positive length, the graph against time of $\dot x$ has dimension one. Each of $\dot y,\dot z$ has graph dimension $4/3$. For the corresponding forward differences in the last two channels the graph counts are comparable to $\varepsilon^{-1}\max\{\varepsilon,h\}^{-1/3}$ uniformly at small scales and steps. For the first channel they are comparable to $\varepsilon^{-1}$.
* Each of the fifteen coordinate pairs from $(x,y,z,\dot x,\dot y,\dot z)$ has a trajectory closure with nonempty planar interior. This includes the three individual phase portraits $(x,\dot x),(y,\dot y),(z,\dot z)$. The interior conclusion persists for all sufficiently small forward difference steps in place of velocities.

**Proof.** For the time graphs use (20.3) along the phase line. Each independent variable $a$ or $b$ there is an invertible affine function of time in lifted coordinates. On a smaller interval where $q(a)$ is bounded away from zero the same Lipschitz subtraction and division recover the graph of $W_\tau$, with $\tau=h$ or $\lambda h$. A smaller interval always exists. The transient adds a uniformly Lipschitz function of time. This proves the first assertion by (20.5) and Section 20.4.

For the coordinate pairs work on the steady torus. Among $x,y,z,\dot x$ every pair has a rank chart. For the state this was shown in Section 20.2. Since $\dot x=-1.12x+1.4y$, this also proves the assertion for $(x,\dot x)$ and $(y,\dot x)$. For $(z,\dot x)$ the same Fourier minor argument uses, up to a nonzero constant, the ratio

$$
\frac{i\Omega(i\Omega+4.8)}{i\Omega+1.12}.
$$

Its real part is $(4.8-1.12)\Omega^2/(\Omega^2+1.12^2)$, different at $10$ and $\lambda$ since $\lambda$ is irrational.

For a pair consisting of one of these four smooth readings $g$ and one driven velocity, use coordinates $(g,a)$ for $\dot y$ or $(g,b)$ for $\dot z$. These are valid on some open chart because $g$ has nonzero Fourier coefficients at both $(10,0)$ and $(0,1)$, hence neither phase derivative is identically zero. Shrink the chart away from the zeros of $q$. On a line of constant $g$ the velocity is a nonvanishing $C^1$ multiple of $w$ in the other coordinate plus a $C^1$ term. It cannot be constant on an interval, by the graph dimension of $w$. Choose two points on this line with distinct velocity values. By continuity they still bracket a common open interval of velocities for all nearby values of $g$. This gives a rectangle in the image.

Finally consider $(\dot y,\dot z)$. Fix phase intervals on which $|q|$ has a positive lower bound. In each choose a cell of the same length $\delta=2\pi 10^{-n}$ for large $n$. On any such cell $w$ has oscillation at least $c_0\delta^{2/3}$ with $c_0>0$ independent of the cell and $n$. Indeed the first $n-1$ terms have Lipschitz constant $O(10^{n/3})$. After rescaling the cell to $[0,2\pi]$, subtracting the value at its left endpoint and multiplying by $10^{2n/3}$, their contributions have uniformly bounded Lipschitz constants. The remaining terms give the fixed function $\cos v+w(v)-\cos 0-w(0)$. If rescaled oscillations could tend to zero, this fixed function would be a uniform limit of functions with uniformly bounded Lipschitz constants, contradicting its graph dimension.

Use the extrema of $w$ on each cell as endpoints of a smaller phase rectangle. In $\dot y$ and $\dot z$ freeze the smooth additive terms and the multiplier $q$ at one corner. Each velocity then takes two constant values separated by at least $c_1\delta^{2/3}$ on its respective pair of opposite faces. Unfreezing costs $O(\delta)$ uniformly. For large $n$ all targets in the middle thirds of both ranges still have opposite strict signs for the corresponding coordinate errors on opposite faces. The Poincaré–Miranda theorem gives a preimage of every such target.

All these interior arguments have strict margins on opposite faces of a suitable rectangle, using local output coordinates in the rank case. Thus they also apply under small uniform perturbations by forward differences, via the same theorem. The steady images lie in the zero-start closures, so the conclusions carry over. ∎

---

[← Critical Cantor set](19-critical.md) · [Article contents](README.md) · [Delay laws →](21-delays.md)
