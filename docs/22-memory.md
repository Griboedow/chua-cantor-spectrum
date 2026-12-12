# 22. Infinite memory with smooth laws for every finite observation

[Article contents](README.md) · Section 22 of 25

A bank of exponentially fading memories receives one signal from two clocks. Keeping the full state determines both phases. At an exceptional frequency ratio, **every** finite list of independent linear measurements has a smooth joint density. This includes measurements chosen after seeing the entire construction. Even the states consistent with a typical finite reading have infinite Hausdorff dimension.

The same dichotomy holds in time. No finite history of a nonzero scalar sensor determines its next reading almost surely. Yet an infinite sampled past recovers the phases, with one sampling step working for all the sensors and all the exceptional ratios.

## 22.1 · The memory and the result

Let $H=\ell^2(\mathbb N;\mathbb R)$ with indices starting at one. Use the $2\pi$-periodic torus, normalized Haar measure $\sigma$, phases $\theta=(a,b)$ and $\omega_\lambda=(1,\lambda)$. Consider

$$
\dot\theta=\omega_\lambda,\qquad
\dot x_j=-j x_j+2^{-j}f(\theta),\qquad j\ge1.
\tag{22.1}
$$

For a continuous real profile the unique bounded entire response is $x(t)=U_\lambda(\theta+t\omega_\lambda)$ with

$$
U_{\lambda,j}(\theta)=2^{-j}\int_0^\infty e^{-jv} f(\theta-v\omega_\lambda)\,dv .
\tag{22.2}
$$

Indeed $|U_{\lambda,j}|\le 2^{-j}\|f\|_\infty/j$, so the response lies in the domain of the diagonal generator. Its time derivatives of order one are bounded coordinatewise by $2^{1-j}\|f\|_\infty$, giving a uniform Lipschitz bound in time in $H$. For a common driving phase, differences contract in norm by a factor at most $e^{-t}$ in forward time. This also proves uniqueness.

Write $K_\lambda=U_\lambda(\mathbb T^2)$ and for a list $\mathbf t=(t_1,\ldots,t_p)$ of distinct real times put

$$
W_{\lambda,\mathbf t}(\theta)
=\big(U_\lambda(\theta+t_i\omega_\lambda)\big)_{i=1}^p,\qquad
K_{\lambda,\mathbf t}=W_{\lambda,\mathbf t}(\mathbb T^2)\subset H^p .
$$

At irrational ratios these are orbit closures. Their Haar image laws are the limiting time distributions from every initial phase, by unique ergodicity.

<a id="thm-memory"></a>

### Theorem 22.1 · All finite linear observations at once

Suppose $E$ is a nonempty compact set of irrationals satisfying

$$
\log N_{2^{-n}}(E)=O(n^{1/4}),
\tag{22.3}
$$

where $N_r$ counts covering balls of radius $r$. There is an arbitrarily small continuous scalar profile $f$ with absolutely summable Fourier coefficients and the following properties.

1. For **every irrational** $\lambda$, $U_\lambda$ is a homeomorphism onto $K_\lambda$. The induced dynamics on this set are conjugate to the two-clock translation and have zero topological entropy.
2. For **every** $\lambda\in E$, every $p,m\ge1$, every list of distinct times, and every bounded surjective real linear map $L:H^p\to\mathbb R^m$, the law $(LW_{\lambda,\mathbf t})_*\sigma$ has a compactly supported $C^\infty$ density. For fixed $L$ all spatial derivatives are jointly continuous in position, ratio in $E$ and distinct times. The image $L K_{\lambda,\mathbf t}$ contains an open ball. Over every point where this density is positive the fiber in $K_{\lambda,\mathbf t}$ has infinite Hausdorff dimension.
3. For **every irrational** $\lambda\notin E$, $U_\lambda$ is $C^1$ and $\dim_{\rm H}K_\lambda=\dim_{\rm B}K_\lambda=2$. Every single-time surjection $L:H\to\mathbb R^m$ gives both dimensions $\min(m,2)$ for $LK_\lambda$. All finite lists of snapshots have $C^1$ phase maps there.
4. There is a common $h>0$ such that at every $\lambda\in E$ the samples $\langle w,U_\lambda(\theta-nh\omega_\lambda)\rangle$, $n=0,1,\ldots$, determine $\theta$ for each fixed $0\ne w\in H$ and known $\lambda$.

In particular, every finite subset of coordinates has a smooth joint law on $E$. There $\dim_{\rm H}K_\lambda=\infty$ by projection onto arbitrarily many coordinates. The state set itself is compact and has empty interior in $H$. At rational ratios each individual steady orbit is periodic.

For an explicit set take

$$
E=\left\{1+\sum_{j=1}^\infty(1+u_j)2^{-2j^4}:
u_j\in\{0,1\}\right\}.
\tag{22.4}
$$

Exactly one binary digit is set in each pair of positions $2j^4-1,2j^4$ after the point. Unbounded zero gaps and infinitely many ones exclude eventual periodicity. The coding is a continuous injection of the compact binary sequence space, so this is a Cantor set. The number of occupied binary intervals at depth $n$ is $2^{(n/2)^{1/4}+O(1)}$, and each radius-$2^{-n}$ ball meets only a bounded number of these. Thus $\log N_{2^{-n}}(E)\asymp n^{1/4}$.

## 22.2 · Construction and recovery from the state

A Fourier mode with temporal frequency $\tau$ acquires the complex vector multiplier

$$
v(\tau)=\left(\frac{2^{-j}}{j+i\tau}\right)_{j\ge1},\qquad
\|v(\tau)\|\le\frac{C}{1+|\tau|},\qquad
\|v'(\tau)\|\le C .
$$

Use a deterministic background

$$
f_0(a,b)=\cos b+\sum_{\ell\ge1}e^{-\ell}\cos(\ell a)
+\sum_{r\ge0}e^{-(24r+3)}\cos((24r+3)b).
$$

For $n\ge9$ put $Q_n=2^n$ and

$$
P_n=\{s\in\mathbb Z:\min_{\lambda\in E}|s+\lambda Q_n|\le1/2\}.
$$

By (22.3), $|P_n|\le C\exp(C n^{1/4})$, since each covering ball gives only boundedly many integers. Let $Z_{nskd}$ have independent standard normal real and imaginary parts, independently for each label. Use $\beta=1/3$ and set

$$
f=f_0+\operatorname{Re}\sum_{n\ge9}e^{-n^\beta}
\sum_{s\in P_n}\ \sum_{|k|,|d|\le n}
Z_{nskd}\exp\big(i((s+k)a+(Q_n+24d)b)\big).
\tag{22.5}
$$

The integer offsets have two purposes. They give a dense set of available temporal frequencies in the limit and keep the high vertical indices divisible by eight and coprime to three. Every $Q_n+24d$ is positive and comparable to $Q_n$.

The expected sum of absolute amplitudes remains finite even after multiplying block $n$ by $e^{n^\beta/2}$. Almost surely the series converges absolutely and the block sums are bounded by $C_f e^{-n^\beta/2}$. Every represented frequency has nonzero coefficient almost surely, by nondegeneracy and countability. Repeated frequencies have independent labels in (22.5). The background frequencies are disjoint from the random ones. We will fix one realization after all the probability-one conclusions. Scaling by any positive constant preserves the assertions.

Change variables $u=e^{-v}$ in (22.2) to get

$$
2^j U_{\lambda,j}(\theta)=
\int_0^1 u^{j-1}f(\theta+\omega_\lambda\log u)\,du .
$$

Equality of states gives equality of all these moments. Polynomial density in $L^2[0,1]$ gives equality of the past signals almost everywhere, and continuity gives equality throughout $0<u\le1$. For irrational $\lambda$ the negative orbit is dense. The phase difference must therefore be a translation symmetry of $f$. Its nonzero coefficients at $(1,0)$ and $(0,1)$ force this translation to be zero. A continuous injection from the compact torus is a homeomorphism onto its image. Transporting the translation flow proves assertion 1, including zero entropy since translations are isometries.

## 22.3 · Which sensors can miss a frequency?

For a real sensor $w$ use the complex-linear extension of the pairing and write

$$
G_w(\tau)=\sum_{j\ge1}\frac{2^{-j}w_j}{j+i\tau}.
$$

For a finite set of distinct coordinates $j_1,\ldots,j_m$ and distinct real $\tau_1,\ldots,\tau_m$ the matrix $(2^{-j_a}/(j_a+i\tau_b))_{a,b}$ is invertible by the Cauchy determinant. Two further facts handle unrestricted sensors.

**Single time.** For every nonzero $w$, even with complex entries, $G_w(\tau)$ is nonzero for all sufficiently large $|\tau|$. Indeed some moment $M_r=\sum_j j^r 2^{-j}w_j$ is nonzero. Otherwise the analytic function $\sum_j 2^{-j}w_j e^{jz}$ would have all derivatives zero at $z=0$, forcing every coefficient of its power series in $e^z$ to vanish. For the first such $r$, finite geometric expansion gives

$$
G_w(\tau)=\frac{(-1)^r M_r}{(i\tau)^{r+1}}+O_w(|\tau|^{-r-2}).
$$

The remainder bound follows from $|j+i\tau|\ge|\tau|$ and summability with weight $j^{r+1}$. In particular, for a surjection $L:H\to\mathbb R^m$ the vectors $L v(\tau)$ along any unbounded sequence span $\mathbb C^m$, since a nonzero complex annihilator would give such a $w$.

**Several times.** For $w=(w_1,\ldots,w_p)\in H^p$ define

$$
T_{\mathbf t,w}(\tau)=\sum_{i=1}^p e^{i\tau t_i}G_{w_i}(\tau).
$$

This function cannot vanish identically for distinct times and nonzero $w$. It is the Fourier transform, with sign $-i\tau u$, of the integrable kernel

$$
\sum_{i=1}^p \mathbf 1_{\{u\ge-t_i\}}
\sum_{j\ge1}2^{-j}w_{ij}e^{-j(u+t_i)} .
$$

If the transform vanishes, Fourier uniqueness makes the kernel zero almost everywhere. On the first open interval following the leftmost starting point, only the largest $t_i$ contributes. Analyticity in $e^{-(u+t_i)}$ forces the whole corresponding row to vanish. Removing that row and repeating proves the claim.

Fix $p$ and a positive integer $J$. Restrict the times to $|t_i|\le J$, $|t_i-t_l|\ge 1/J$ for $i\ne l$. Let $\Pi_J$ retain the first $J$ coordinates of each row and set

$$
A_J=\{w\in H^p:\|w\|\le J,\ \|\Pi_J w\|\ge J^{-1}\}.
$$

This set is weakly compact, since the finite-rank projection is weak-to-norm continuous and the Hilbert ball is weakly compact. Uniformly for these times, $w\in A_J$, $\lambda\in E$ and $|\tau_0|\le1/2$, there are integers $|k|,|d|\le M$ such that

$$
|T_{\mathbf t,w}(\tau_0+k+24d\lambda)|\ge c>0 .
\tag{22.6}
$$

Indeed, the unrestricted frequencies are dense by irrationality. Each parameter tuple has some nonzero test by the preceding kernel argument. For fixed $k,d$ the test is jointly continuous, since the paired vectors vary in norm and the weakly varying sensors are bounded. A finite subcover by neighborhoods with positive lower bounds gives $M,c$ depending only on $E,p,J$.

## 22.4 · Rapid decay uniform over infinitely many sensors

Let

$$
F_{\lambda,\mathbf t}(Rw)=
\int_{\mathbb T^2}e^{-iR\langle w,W_{\lambda,\mathbf t}(\theta)\rangle}\,d\sigma(\theta).
$$

We adapt the phase-pair argument of [Section 13](13-volume.md#thm-volume-fourier). Keep the parameter restrictions from (22.6). We first prove the uniform estimate, for large $R$,

$$
\mathbb E |F_{\lambda,\mathbf t}(Rw)|^2
\le C\exp\big(-c(\log R)^{1/\beta}\big).
\tag{22.7}
$$

Partition a fundamental square into finitely many cells of sufficiently small diameter. By Cauchy–Schwarz the squared modulus of the integral is bounded by the number of cells times the sum of the squared moduli of the cell integrals. In each double integral write

$$
s'=a-a',\qquad r=b-b'-\lambda s'.
$$

For $r\ne0$ take $n$ with $1\le 2^n|r|<2$. The cells can ensure $n\ge\max(9,M)$. Choose an integer $s$ nearest to $-Q_n\lambda$, and apply (22.6) at $\tau_0=s+Q_n\lambda$. For the resulting label the phase difference is

$$
(Q_n+24d)r+(\tau_0+k+24d\lambda)s'.
$$

By further shrinking the cells, the sum of the absolute errors from $24dr$ and the last term is at most $1/2$ uniformly. Thus the absolute phase difference lies between $1/2$ and $5/2$, and the complex chord has length bounded below. This one independent Gaussian contributes at least $c e^{-2n^\beta}$ to the variance of the scalar response difference, by (22.6). All other variances add. The deterministic background contributes only a unit complex factor to the characteristic function. The integrand after expectation is bounded in modulus by

$$
\exp\big(-c R^2 e^{-2n^\beta}\big).
$$

If $n\le(\tfrac12\log R)^{1/\beta}$ this is at most $e^{-cR}$. The remaining pairs, including $r=0$, have measure at most $C\exp(-c(\log R)^{1/\beta})$, by integrating in $b'$ first. This proves (22.7).

**Interpolation in the ratio.** For $0<\delta=|\lambda-\lambda'|<1/2$ we have

$$
\|W_{\lambda,\mathbf t}-W_{\lambda',\mathbf t}\|_\infty
\le C_{f,p,J}\left(\delta+\sum_{n\ge9}e^{-n^\beta/2}
\min(1,2^n\delta)\right)
\le C_{f,p,J} e^{-c'(\log(1/\delta))^\beta}.
\tag{22.8}
$$

The first estimate uses the bounded derivative of $e^{i\tau t_i}v(\tau)$ for bounded times, the vertical frequency bound, and the smooth background. Split the sum at $\tfrac12\log_2(1/\delta)$ to obtain the second. The constant $c'>0$ can be deterministic. In the times themselves the bound is Lipschitz by (22.2).

**Nets and the probability-one event.** Take dyadic $R$ and an integer $B\ge1$. Use nets with centers in the indicated parameter sets.

- For $\lambda\in E$ use mesh $\exp(-A(\log R)^{1/\beta})$ with $A$ sufficiently large in terms of $B$ and (22.8). By (22.3) the logarithm of the net size is $O_A((\log R)^{1/(4\beta)})$.
- Use mesh $R^{-B-3}$ in the compact set of times, costing $O_{p,J,B}(\log R)$ in log size.
- Put $D=\lceil(B+3)\log_2 R\rceil$. Use a Euclidean net of mesh $R^{-B-3}$ in $\Pi_D A_J$, lifting its centers to $A_J$. The log size is $O_{p,J,B}((\log R)^2)$ by the ball covering bound in dimension $pD$. The unobserved tail costs at most $C_{f,p,J}2^{-D}$ in the pairing, by (22.2).

Markov's inequality at threshold $R^{-B}$ and the union bound give failure probability at most

$$
C R^{2B}\exp\big(C_{p,J,B,A}(\log R)^2-c(\log R)^3\big)
$$

for $\beta=1/3$. This is summable along dyadic scales. Interpolation contributes $O_{f,p,J,B}(R^{-B-2})$ after the factor $R$ in the exponent, choosing $A$ so $c'A^\beta>B+3$. By Borel–Cantelli and countable intersection over $p,J,B$, almost surely

$$
\sup_{\lambda\in E,\ \mathbf t,\ w\in A_J}
|F_{\lambda,\mathbf t}(Rw)|=O_{f,p,J,B}(R^{-B})
\tag{22.9}
$$

for dyadic $R$, with the stated restrictions on times. Fix one realization satisfying this and the earlier almost sure properties.

For a fixed surjection $L$ the compact annulus $\{L^*\eta:1\le|\eta|\le2\}$ misses zero. It lies in $A_J$ for all sufficiently large $J$ by uniform convergence of the coordinate truncations on compact sets. For $R\le|\xi|<2R$ take $w=L^*\xi/R$. Thus the characteristic function of the observed law decays faster than any power, locally uniformly in distinct times and uniformly on $E$. Fourier inversion and dominated convergence, using (22.8), give the claimed smooth densities and joint continuity. The event used in (22.9) precedes the choice of $L$, so the conclusion holds for all surjections simultaneously.

For the coordinate assertion alone one may take **$\beta=1/2$** in (22.5). For each fixed finite-dimensional space of sensors use a norm net in its intersection with $A_J$, with logarithmic cost $O(\log R)$. Now the squared logarithm in the negative exponent of (22.7) suffices. Countable intersection covers all finite coordinate subsets, or any prescribed countable family of finite-rank observations.

## 22.5 · Interior, fibers and prediction

Haar measure has full support and the maps are continuous on a compact domain, so the support of the observed law is precisely $L K_{\lambda,\mathbf t}$. A continuous probability density is positive on some open ball. For a fixed $L$ the radius may be chosen uniformly over compact parameter sets in $E$ and distinct times, by joint continuity and a finite cover.

Let $z$ be any point where the density $g_L(z)>0$. For any $k\ge1$ add $k$ bounded linear functionals $M$ so that $(L,M)$ remains surjective, possible since $H^p$ is infinite dimensional. Marginalization gives

$$
g_L(z)=\int_{\mathbb R^k}g_{(L,M)}(z,y)\,dy
$$

at every $z$ by continuity and compact support. Thus $M(K_{\lambda,\mathbf t}\cap L^{-1}(z))$ contains a ball in $\mathbb R^k$. Lipschitz maps cannot increase Hausdorff dimension, so this fiber has dimension at least $k$ for every $k$. In fact the set of compatible states at **any single time** has infinite Hausdorff dimension. Include that time as one extra entry if needed, extending $L$ by zero. Choose the $k$ new functionals on just that copy of $H$, linearly independent and orthogonal to the projection of $\operatorname{ran}L^*$ onto it. The joint map is still onto, so the same argument applies to that snapshot alone. This completes assertion 2.

In particular the readings of the same nonzero sensor at any finite list of distinct times have a smooth joint law, since the measurement map on $H^p$ is surjective. A measurable predictor of an additional reading from this finite list is exactly right with probability zero, by the zero Lebesgue measure of its graph.

To recover the phases from an infinite past, choose $h>0$ such that

$$
h(k+\lambda l)\notin 2\pi\mathbb Z
\quad\text{for all }\lambda\in E,\quad (k,l)\in\mathbb Z^2\setminus\{0\}.
$$

Almost every $h$ works. Indeed $E$ is null by (22.3), and for each integer pair the denominator $k+\lambda l$ is bounded away from zero on $E$. The forbidden steps are a countable union of null images under $\lambda\mapsto 2\pi r/(k+\lambda l)$, $r\in\mathbb Z$.

For a fixed mode $(k,l)$ multiply the past samples by $e^{inh(k+\lambda l)}$ and take Cesàro means. Absolute convergence and the choice of $h$ give exactly

$$
\widehat f(k,l)G_w(k+\lambda l)e^{i(ka+lb)}.
$$

By Section 22.3 the coefficients at all sufficiently large horizontal indices are visible, and consecutive ones give $e^{ia}$. The vertical background gives $e^{i3b}$, since any tail of the indices $24r+3$ has greatest common divisor three. Finally take $s$ nearest to $-2^n\lambda$ and $k'=n,d=0$ in (22.5). The frequency of $(s+k',2^n)$ is $n+O(1)$ and is visible for sufficiently large $n$. Knowing $e^{ia}$ gives $e^{i2^n b}$. Since $\gcd(2^n,3)=1$, this recovers $e^{ib}$ and proves assertion 4.

## 22.6 · Exact dimension away from the exceptional set

For fixed $\lambda\notin E$ each high mode has temporal frequency of modulus at least

$$
2^n\operatorname{dist}(\lambda,E)-1/2-(1+24|\lambda|)n .
$$

For all large $n$ this is bounded below by $c_\lambda 2^n$. The factor $\|v\|=O_\lambda(2^{-n})$ pays for one phase derivative, so the differentiated response series converges absolutely in $H$. All images under consideration have upper box dimension at most two.

For a scalar surjection the horizontal background gives a nonconstant image by Section 22.3, hence an interval of positive length. For $m\ge2$ keep the first two rows, denoting that map by $L_2$. Choose a large $q=24r+3$ with $L_2v(\lambda q)\ne0$ and then $\ell\ge1$ with $L_2v(\ell)$ linearly independent of it over $\mathbb C$, possible by Section 22.3 for every irrational $\lambda$.

In the Jacobian determinant of $L_2 U_\lambda$, the Fourier coefficient at $(\ell,q)$ comes solely from $(\ell,0)$ and $(0,q)$. Indeed vertical indices of the high modes are multiples of eight, each coprime to three. To sum to $q\equiv3\bmod 8$, one even and one odd index are required, and the odd one must be a positive index $24r'+3$. Their difference is divisible by three, excluding all high indices. The only remaining even index is zero. Consequently the coefficient is

$$
-\ell q\,\widehat f(\ell,0)\widehat f(0,q)
\det\big[L_2v(\ell),L_2v(\lambda q)\big]\ne0 .
$$

The inverse function theorem gives an open planar patch in the two-row image. This proves the matching dimension lower bounds, completing assertion 3 and the theorem. ∎

## 22.7 · A necessary size bound for the exceptional ratios

### Proposition 22.2 · Arbitrarily high-dimensional densities force a zero-dimensional set of ratios

For **any** continuous $f$ in (22.1), the ratios where the Haar response law has absolutely continuous images under bounded finite-dimensional linear observations of arbitrarily large dimension form a set of Hausdorff dimension zero. The same holds allowing finite lists of snapshots, even if the lists and maps depend on the ratio.

**Proof.** Fix $0<s<1$ and put

$$
A_D(\lambda)=\sum_{D/2<|l|\le D}\ \sum_{k\in\mathbb Z}
\|v(k+\lambda l)\|^2|\widehat f(k,l)|^2
$$

for dyadic $D\ge1$. For any $1/D$-separated set of ratios the sum of $A_D$ over that set is at most $C\|f\|_2^2$. Indeed for fixed $k,l$ the arguments of $v$ are $1/2$-separated, so the squared decay is summable, as in [the band estimate](03-bound.md#eq-band-cost). On a bounded ratio interval, if $\sum_D D^{2s}A_D(\lambda)$ diverges, then $D^{2s}A_D(\lambda)\ge n^{-2}$ for infinitely many $D=2^n$, $n\ge1$. A maximal $1/D$-separated subset of each such level has at most $C n^2 D^{2s}$ members. The limsup covering therefore gives Hausdorff dimension at most $2s$ for these ratios.

At any other ratio, Parseval and $|e^{ilr}-1|\le C_s|lr|^s$ give

$$
\int\|U_\lambda(a,b+r)-U_\lambda(a,b)\|^2\,d\sigma
\le C_\lambda |r|^{2s}.
$$

The same bound holds for every finite list of time shifts, with a factor $p$. In the coordinates $(t,u)\mapsto(t,u+\lambda t)$ on the phase square the response is uniformly Lipschitz in $t$. Partition this square into rectangles of side lengths comparable to $\varepsilon$ in $t$ and $\varepsilon^{1/s}$ in $u$. Approximate the snapshot vector on each rectangle by its mean. The integrated squared error is $O_{\lambda,p}(\varepsilon^2)$. Indeed Jensen bounds it by the sum of the integrated squared pair differences within rectangles divided by their areas. Integrating first with the displacement fixed, the flow bound and the transverse estimate bound that integral by $C_{\lambda,p}(|\Delta t|^2+|\Delta u|^{2s})$. Integrating over displacements and dividing by the common area gives the claim.

Thus at least half the probability lies in $O(\varepsilon^{-1-1/s})$ balls of radius $C_{\lambda,p}\varepsilon$ around these means. Under any bounded linear observation into $\mathbb R^m$ with $m>1+1/s$, the corresponding balls have total volume tending to zero. This contradicts absolute continuity of the observed probability. The ratios in the proposition must therefore lie in the divergence set for every $s$, and $s\downarrow0$ proves the assertion. ∎

The argument concerns the law. It does not bound the dimension of an exceptional null subset of its support. Also, for any globally $\alpha$-Hölder forcing with $\alpha>0$, (22.2) itself gives a uniform transverse Hölder bound. The same rectangles with $s=\alpha$ then cover the entire image at scale $O(\varepsilon)$, giving upper box dimension at most $1+1/\alpha$. The loss of every positive Hölder exponent in Theorem 22.1 is necessary.

[Section 24.1](24-criterion.md#thm-criterion) strengthens this obstruction to packing dimension zero, even for laws with only a nonzero absolutely continuous component.

## 22.8 · Context

[Naito, Remark 5](07-references.md#ref-8) discusses dimension changes with frequency parameters in quasiperiodic dynamics. [Kudryashova and Reitmann](https://doi.org/10.3934/jcd.2022020) study contraction for Volterra systems via realization theory and frequency methods. The Gaussian Fourier argument here belongs to the wider study of image measures and local times, including [Shieh and Xiao](https://doi.org/10.4064/sm176-1-3). The particular claim proved above combines one fixed scalar profile, a prescribed exceptional set, unrestricted finite linear measurements of multiple snapshots, and recovery from every nonzero scalar sensor. The construction proves existence by a probability-one argument. It supplies explicit exceptional ratios and an ensemble of profiles, leaving the choice of a particular deterministic coefficient sequence unspecified.

---

[← Delay laws](21-delays.md) · [Article contents](README.md) · [Finite experiments →](23-records.md)
