# 23. What finite records cannot identify

[Article contents](README.md) · Section 23 of 25

Run Example 3 of Anikushin, Reitmann and Romanov at the golden ratio. Record the forcing and all three state coordinates continuously, with infinite precision, for as long a finite interval as desired. Even if the experiment starts in the exact steady state, the same record is compatible with every dimension from $2$ to $5/2$. This remains true after finitely many repetitions with different phases and ratios. One can even prescribe an entire spectrum of dimensions in the unobserved part of phase space.

The unknown here is the **forcing profile**. With the published formula known, [Theorem 6.1](06-audit.md#thm-published-audit) gives dimension two. We keep the equations, parameters, initial phases, ratios and second input channel fixed, and allow an arbitrarily small change in the third channel in the original Hölder norm.

## 23.1 · The observation problem

Use the notation of [Section 1](01-system.md#eq-chua) and the two drives $F^{(j)}$ of [Section 6](06-audit.md), $j=1,3$, from [[1, Sections 5.1 and 5.3](07-references.md#ref-1)]. Put $\alpha=2/3$. A finite design specifies finitely many arcs

$$
A_i=\{\theta_i+t\omega_{\lambda_i}:s_i\le t\le t_i\}
\subset\mathbb T^2,\qquad -\infty<s_i\le t_i<\infty .
$$

Write $A=\bigcup_i A_i$ and let $\Lambda$ be the finite set of ratios used. We may include finitely many additional ratios in $\Lambda$. Let $W$ be **any** nonempty open subset of $\mathbb T^2\setminus A$. Such sets exist since the compact union of arcs has area zero.

<a id="thm-records"></a>

### Theorem 23.1 · Exact agreement with a prescribed dimension spectrum

Let $H:\mathbb R\to[2,5/2]$ be of Baire class one and satisfy

$$
\dim_{\rm P}\{\lambda:H(\lambda)>t\}
\le d(t):=\frac{2}{t-1}-\frac43
\qquad (2<t<5/2).
\tag{23.1}
$$

For every $\eta>0$ there is a single nonzero real $g$ with $\|g\|_{C^{0,\alpha}}<\eta$ and support compactly contained in $W$ such that both drives

$$
\widetilde F^{(j)}=F^{(j)}+e_3g,\qquad j=1,3,
$$

have the following properties.

1. For each $\lambda\in\Lambda$ the complete bounded central responses of the original and modified systems agree at **every phase outside $W$**. In particular every recorded input and steady state agrees pointwise on the full observation interval. Records starting at the same specified state at the beginning of each interval agree as well.
2. At every irrational $\lambda$, for every initial phase, the modified steady trajectory closure and the modified forward trajectory closure from zero both have Hausdorff, packing, lower box and upper box dimensions $H(\lambda)$. This includes the irrational ratios at which the records were taken.
3. We can require equality of any prescribed finite list of real linear measurements of the drives and their central steady maps at arbitrary fixed ratios. For instance, the means and any finite set of complex Fourier coefficients can all be kept exactly.

In item 3 the measurements are defined on the corresponding function spaces. Each real or imaginary part counts as one real measurement. The central responses in both systems are locally exponentially attracting.

### Consequences

* **One measured ratio.** Take $H(\varphi)=5/2$ at $\varphi=(1+\sqrt5)/2$ and $H=2$ elsewhere. The original and modified closures differ in dimension by $1/2$ at the very ratio being measured. Any single numerical answer from these data has worst-case absolute error at least $1/4$. More generally assign arbitrary values in $[2,5/2]$ at finitely many distinct irrational ratios and two elsewhere.
* **A prescribed Cantor set.** For any compact set $E$ of irrationals with $\dim_{\rm P}E\le d<2/3$, prescribe $1+1/(2/3+d/2)$ on $E$ and two elsewhere. The prescription is upper semicontinuous and satisfies (23.1). At $d=0$ this hides the maximum dimension on a whole Cantor set. One such set containing $\varphi$ is $\varphi+sC$ with $C=\{\sum_{k\ge1}a_k 2^{-k^2}:a_k\in\{0,1\}\}$ and a suitable $s>0$. Each digit outweighs the entire tail, so the coding is a homeomorphism from binary sequence space. Indeed its first $\lceil\sqrt n\rceil$ digits of choice suffice at scale $2^{-n}$, giving upper box dimension zero. For each rational $r$ the positive scales producing $r$ form a null set by applying $x\mapsto(r-\varphi)/x$ on the pieces $x\ge 1/m$, $m\ge1$.
* **All levels simultaneously.** Use the prescription in [Theorem 9.2](09-spectrum.md#thm-full-spectrum). For each $2<t\le5/2$ the exact level among irrational ratios is a Cantor set of Hausdorff, packing and box dimensions $d(t)$. The same records admit this entire spectrum and the constant spectrum two.

The proof has two distinct tasks. Localizing the input alone can leave a detectable steady response through the infinite past. We first cancel this memory exactly at the measured ratios. Then we show that the localization and cancellation preserve enough independent variations to realize the spectrum.

## 23.2 · Canceling the past at finitely many ratios

Write $T_vh(\theta)=h(\theta-v)$ and use the linear response operator

$$
R_\lambda h=\int_0^\infty e^{Bt}e_3 T_{t\omega_\lambda}h\,dt .
$$

By [Section 6](06-audit.md) the eigenvalues $\beta_1,\beta_2,\beta_3$ of $B$ are distinct, real and negative. Use a single small $\tau>0$ and the commuting product

$$
\mathcal L=\prod_{\lambda\in\Lambda}\prod_{\ell=1}^3
(I-e^{\beta_\ell\tau}T_{\tau\omega_\lambda}).
\tag{23.2}
$$

An empty product means the identity. For every eigenvalue and corresponding scalar convolution one has

$$
\left(\int_0^\infty e^{\beta_\ell t} T_{t\omega_\lambda}\,dt\right)
(I-e^{\beta_\ell\tau}T_{\tau\omega_\lambda})
=\int_0^\tau e^{\beta_\ell t}T_{t\omega_\lambda}\,dt.
\tag{23.3}
$$

This follows by shifting the second integral by $\tau$. Decompose $e^{Bt}e_3$ into its three exponential terms. At each $\lambda\in\Lambda$, cancel the matching factor for each term separately in $R_\lambda\mathcal L$. All remaining factors only translate by zero or one step. Thus for both $\mathcal L h$ and $R_\lambda\mathcal L h$ the support lies in the sum of $\operatorname{supp} h$ and the finite sum of segments $\sum_{\mu\in\Lambda}\sum_{\ell=1}^3[0,\tau]\omega_\mu$.

Let $p_0$ denote the number of additional linear measurements and $L=p_0+1$. Choose $L$ disjoint open rectangles $W_l$ with closures inside $W$ in local phase coordinates. Choose $\tau$ so small that the indicated sum of segments added to the center of each rectangle stays in its interior, without any coordinate wrapping. Around each center choose a smaller open rectangle $V_l$ of first-coordinate width less than $\tau/2$ with the same containment for its closure. If $h$ is supported in $V_l$, both preceding supports lie inside $W_l$. Moreover

$$
\mathcal L h=h\quad\text{on }V_l .
\tag{23.4}
$$

Every term in (23.2) other than the identity shifts the support forward by at least $\tau$ in the first coordinate. These facts apply componentwise to vector functions.

## 23.3 · Random functions on the rectangles

Choose smooth real cutoffs $\chi_l$ supported in $V_l$ and equal to one on neighborhoods of closed rectangles $K_l\subset V_l$ of positive area. For every $l$ and every two-component multi-index $\nu$ of order $|\nu|\le3$ take an independent copy $f_{l,\nu}$ of [the series (9.2)](09-spectrum.md#thm-spectrum) for the prescription $H$. Define

$$
h_l=\sum_{|\nu|\le3}(\partial^\nu\chi_l) f_{l,\nu},
\qquad g_c=\kappa\sum_{l=1}^L c_l\mathcal L h_l,
\qquad c\in\mathbb R^L,\quad |c|_2=1 .
\tag{23.5}
$$

The derivatives here fall only on smooth cutoffs. Their independent coefficients will let us solve the response equation exactly for individual test variations. We recall the ingredients of the series to specify the estimates used below.

For each rational $2<t<5/2$ and integer $r\ge1$, cover $\{H>t\}$ by countably many nonempty compact subsets of upper box dimension at most $d(t)+1/r$. List them as $E_j$ with labels $t_j,r_j$, using new indices for the packets. This is possible by (23.1) and the compact decomposition of Baire-one strict level sets in [Section 9.1](09-spectrum.md#thm-spectrum). Similarly use compact covers $F_i\subset\{H<u_i\}$ for all rational thresholds $2<u_i<5/2$. Put

$$
\begin{aligned}
M_j&=2+\max_{\lambda\in E_j}|\lambda|,\\
\delta_j&=\min\big(\{1\}\cup
\{\operatorname{dist}(E_j,F_i):i\le j,\ u_i\le t_j\}\big)>0,\qquad
w_j=2^{-j}\delta_j/M_j^2 .
\end{aligned}
$$

At $Q=2^n$, $n\ge2$, include $j\le n$ with $M_j\le Q$. Use

$$
\begin{aligned}
P_{j,n}&=\{p\in\mathbb Z:\min_{\lambda\in E_j}|p+Q\lambda|\le1/2\},\qquad
N_{j,n}=|P_{j,n}|,\\
b_{j,n}&=\frac{w_jQ^{-\alpha}}{n\sqrt{N_{j,n}+Q^{d(t_j)}}}.
\end{aligned}
$$

Each copy is the sum of real parts of the low families $q=0,4$ and all included high packets

$$
\sum_{k\ge1}2^{-k} Z_{q,k}e^{i(ka+qb)},\qquad
b_{j,n}\sum_{p\in P_{j,n}}\sum_{k=1}^n
2^{-k} Z_{j,n,p,k}e^{i((p+k)a+Qb)} .
$$

All real and imaginary parts are independent uniform variables on $[-1,1]$, even at coincident frequencies with different labels.

By [Section 9.1](09-spectrum.md#thm-spectrum) the series converge absolutely, and almost surely every copy is $C^{0,\alpha}$. Multiplication by smooth functions and finite sums of translations preserve this class. Hence for a sufficiently large deterministic bound on the norms of the finitely many copies the event that all norms obey it has positive probability. Fix a deterministic $\kappa>0$ small enough on that event to ensure $\sup_c\|g_c\|_{C^{0,\alpha}}<\min(\eta,1/4)$. All probability-one assertions below are proved under the original independent law, **before** intersecting with this event.

In the estimates let $U_{\lambda,c}=U^0_\lambda+R_\lambda g_c$, where $U^0_\lambda$ is either published response. On the chosen event these linear maps are the actual steady responses. Indeed the [positive kernels of Section 6](06-audit.md#thm-published-audit) bound the first coordinate in absolute value by $0.53+1.25\|g_c\|_\infty<1$, also from zero. The uniform margin and [exponential decay (1.2)](01-system.md#eq-decay) give local exponential attraction. Equations (23.2)–(23.5) give the asserted agreement outside $W$. Uniqueness for the globally Lipschitz state equation gives agreement for any common initial state over each interval with matching input.

## 23.4 · Upper estimates after multiplication by a cutoff

Fix $\lambda\ne0$. For any smooth amplitude $a_0$ and frequency $m\in\mathbb Z^2$,

$$
R_\lambda(a_0 e^{i m\cdot\theta})
=e^{i m\cdot\theta}\int_0^\infty
e^{Bt}e_3 a_0(\theta-t\omega_\lambda)e^{-it m\cdot\omega_\lambda}\,dt .
$$

The integral, as a function of $\theta$, has $C^1$ norm bounded by $C_{\lambda,a_0}/(1+|m\cdot\omega_\lambda|)$. For large frequencies along the flow, integrate once by parts in $t$, also after a phase derivative. Exponential decay controls the boundary term and the integral of the derivative. The full gradient costs an additional factor $1+|m|$. The operator $\mathcal L$ commutes with $R_\lambda$ and is bounded on these norms.

Suppose $\lambda\in F_i$. For $t_j<u_i$, sum the reciprocal bound over distinct integers $p$ for each $k$. The sum is $O(\log(2+N_{j,n}))=O(n)$ because $N_{j,n}\le C M_jQ\le C Q^2$. The response of each modulated packet thus has supremum and gradient bounded respectively by

$$
C n b_{j,n}\le C w_j Q^{-1/(u_i-1)},\qquad
C M_j Q w_j Q^{-1/(u_i-1)} .
$$

As $\sum_j M_j w_j<\infty$, summing the smaller of the supremum and gradient increment bounds over dyadic levels gives Hölder exponent $1/(u_i-1)$.

For $t_j\ge u_i$, write $\Delta=\operatorname{dist}(E_j,F_i)>0$. We have $(1+|p+k+\lambda Q|)^{-1}\le C n/(Q\Delta)$ by subtracting the errors $1/2$ and $k\le n$ when $Q\Delta>2(n+1)$ and using the trivial bound otherwise. The $C^1$ norm of the response to this packet is at most

$$
C M_j Q b_{j,n}N_{j,n}\frac{n}{Q\Delta}
\le C \frac{M_j^{3/2} w_j}{\Delta} Q^{1/2-\alpha}.
$$

This is summable since $\delta_j\le\Delta$ for $j\ge i$ and the earlier indices are finite. The low families are smooth and the published background is $C^1$ at $\lambda\ne0$ by [Section 6](06-audit.md). The derivative along the flow is bounded by the equation. The [rectangle cover of Section 1](01-system.md) gives upper box dimension at most $u_i$. Take the infimum over the rational thresholds above $H(\lambda)$, using the general bound $1+1/\alpha=5/2$ at the top endpoint.

## 23.5 · Exact variations inside a rectangle

Multiplication by a cutoff changes the response even where the cutoff is one. To obtain a lower bound we construct variations whose responses there are **exactly** the needed trigonometric jets. Use the polynomial $D$ of [Section 1](01-system.md) and define

$$
J_\lambda X=
\begin{pmatrix}
1.4 X\\
(D_\lambda+1.12)X\\
((D_\lambda+1)(D_\lambda+1.12)-1.4)X
\end{pmatrix}.
$$

Substitution in the three equations and uniqueness of the bounded linear response give

$$
R_\lambda\big(D(D_\lambda)X\big)=J_\lambda X
\tag{23.6}
$$

for every smooth $X$. This identity includes the entire past.

Fix $l$ and $c$ with $|c_l|\ge L^{-1/2}$. In one family of frequencies $(p+k,q)$ put $\xi=p+\lambda q$, where $p=0$ in the low families. Let $B_0$ be its amplitude, either $1$ or $b_{j,n}$. For a polynomial $P(z)=\sum_{k=1}^{6m} P_k z^k$ use a family with at least $6m$ terms. Vary the complex coefficient at index $k$ of the $\nu$ copy in rectangle $l$ by

$$
2^k P_k\,
\frac{\lambda^{\nu_2}}{\nu_1!\nu_2!}
D^{(|\nu|)}\big(i(\xi+k)\big),
\qquad |\nu|\le3 .
\tag{23.7}
$$

Here $D^{(r)}$ is the ordinary polynomial derivative. Indeed, expansion of $D(D_\lambda+i(\xi+k))\chi_l$ by Taylor's formula and the binomial theorem gives precisely these multipliers on $\partial^\nu\chi_l$ after canceling $2^{-k}$. Thus the variation in $h_l$, before taking real parts, is

$$
B_0 D(D_\lambda)\big(\chi_l e^{i(pa+qb)}P(e^{ia})\big).
$$

By (23.6) its contribution to $U_{\lambda,c}$ is the corresponding $J_\lambda$ expression followed by $\kappa c_l\mathcal L$. That jet is supported in $V_l$. By (23.4), on $K_l$ the resulting variation is exactly

$$
\kappa c_l B_0 J_\lambda\big(e^{i(pa+qb)}P(e^{ia})\big).
\tag{23.8}
$$

For bounded $\lambda,\xi$ the coefficient changes in (23.7) cost at most a constant depending on those bounds and $m$ times the polynomial coefficient norm. They describe columns in a linear map, so no change of the sampling distribution is involved.

### Joint small-ball estimates

Fix $j$ and a rational $\gamma$ with

$$
\frac1{t_j-1}+\frac1{2r_j}<\gamma<1 .
$$

Since $N_{j,n}\le Q^{d(t_j)+1/r_j+o(1)}$, we have $b_{j,n}\ge c_{j,\gamma} Q^{-\gamma}$ at all sufficiently large $n$. For $\lambda\in E_j$ consider $m$ pairs in $K_l$ whose first endpoints are separated in first angle by at least $\rho$, $0<\rho<1/2$. Suppose both short angular differences $s=a-a'$ and $v=b-b'$ within each pair are at most $h\le c_*\rho^A$ in absolute value. Put $r=v-\lambda s$ and $T=\max(|s|,|r|^\gamma)$ for each pair. With suitable $c_*,C,A>0$ the joint estimate is

$$
\mathbb P\{\text{all }m\text{ response differences have norm }\le u\}
\le C \rho^{-A}\prod_{i=1}^m\min(1,u^3/T_i^3).
\tag{23.9}
$$

A zero denominator contributes one. The constants are uniform on the indicated slope set and on $|c_l|\ge L^{-1/2}$.

Here are the details connecting (23.8) to [Lemma 4.2](04-random.md#lem-rnd-separated). Discard pairs with $T\le u$, whose factors are one. For each retained pair use the low family $q=0$ when $T=|s|$. Otherwise choose $Q=2^n$ with $1\le Q|r|<2$ and $p\in P_{j,n}$ with $|\xi|\le1/2$, possible since $\lambda\in E_j$. Decreasing $c_*$ ensures $n\ge6m$ and the packet bound just proved, so $B_0\ge c' T$ with $c'>0$ in the latter case. Expose only the first $6m$ variables of all ten derivative copies of each chosen family in this rectangle. Repeated families are exposed once.

Writing $z=e^{ia}$ and $L_z=z\,d/dz$, the jet in (23.8) equals $e^{i(pa+qb)}T_\xi(P,L_zP,L_z^2P)^{\mathsf T}$ with the same triangular matrix as in Lemma 4.2, of diagonal $1.4,i,-1$. For pair $i$ the test polynomials

$$
z(z-z_i)^b\prod_{d\ne i}(z-z_d)^3(z-z'_d)^3,\qquad
z_d=e^{\mathrm i a_d},\quad z'_d=e^{\mathrm i a'_d},
$$

vanish to order three at all other endpoints. Here the product runs over pair indices other than $i$ and $b$ is an integer order. These polynomials have degree at most $6m$, zero constant term and coefficients bounded in terms of $m$ alone. For the high family use orders $0,1,2$. The endpoint difference, after removal of $T_\xi$, is the jet matrix at $z_i$ times a phase difference of modulus bounded below, up to $O_m(h)$, since the argument change is $Qr+\xi s$. For $q=0$ use orders $1,2,3$ and divide by $s$. This gives the matrix of the next three derivatives times $i$ up to $O_m(h)$. In both cases the leading triangular matrix has diagonal moduli bounded below by $c_m\rho^{6(m-1)}$, by separation of the other endpoints. Its inverse costs at most $C_m\rho^{-18(m-1)}$. Taking $A$ large and $c_*$ small absorbs the errors.

The normalized differences divided by their respective $T_i$ therefore have a real linear right inverse of norm at most a fixed power of $1/\rho$ times a constant. One solves for each pair separately, takes real parts and adds the solutions. The factor $\kappa c_l$ is bounded away from zero in modulus. The number of exposed variables is bounded in terms of $m$ alone. Cauchy–Binet gives a full row minor with determinant bounded below in modulus by a positive constant times a power of $\rho$. Condition on all variables outside this minor. Bounded density and the volume of the product of balls of radii $u/T_i$ give (23.9) after enlarging $A$. The background and all other terms only shift the centers of these balls.

For the baseline dimension two, on every bounded closed slope interval we also have (23.9) with $T=\max(|s|,|v|)$. Use just $q=0,4$. If $|s|\ge c_0\rho^K T$, the low argument costs at most the extra factor $c_0^{-1}\rho^{-K}$. Otherwise $|v|=T$ and use $q=4$, orders $0,1,2$. After division by $T$ the phase multiplier $(e^{4ib}-e^{4ib'})/T$ has modulus bounded below for close pairs, with jet error $O_m(|s|/T)$. The matrix $T_{4\lambda}$ has bounded inverse on the interval. Take $K>18(m-1)$ and then $c_0$ small to absorb the error. This proves the claimed baseline estimate even at accumulation points of high targets.

## 23.6 · Uniformity over slopes and linear constraints

The vector $c$ will be selected **after** the random functions are known. Pointwise probability-one statements for fixed $c$ would not justify that choice.

Use $d_\gamma=1+1/\gamma$ in the high estimate and $d_\gamma=2$ in the baseline estimate. In either case the integral of a single factor in (23.9) over the two input differences is $O(u^{d_\gamma})$. Indeed the sublevel area at scale $x$ is $O(x^{d_\gamma})$ and $d_\gamma<3$, as in [(4.5)](04-random.md#eq-rnd-integral). For $0<\zeta<d_\gamma$ take $m$ large enough that

$$
m(d_\gamma-\zeta)>2/\alpha+2L .
$$

For $N$ large put $\varepsilon=2^{-N}$, $\rho=(N+1)^{-2}$, $h=c_*\rho^A$. With $\sigma$ normalized phase area define for $\theta\in K_l$

$$
M_u(\theta)=\sigma\{\theta'\in K_l:
\|\theta'-\theta\|_\infty\le h,\quad
\|U_{\lambda,c}(\theta')-U_{\lambda,c}(\theta)\|\le u\}.
$$

Integrating (23.9) gives an expected integral of $\prod_i M_{3\varepsilon}(\theta_i)$ over first-angle separated tuples in $K_l^m$ of at most $C\rho^{-A}\varepsilon^{md_\gamma}$. If $\sigma\{M_{3\varepsilon}>\varepsilon^\zeta\}>4m\rho$, at least $\rho^m$ of product area consists of separated tuples all in this set, by successively excluding strips of width $2\rho$. Markov's inequality bounds the probability of this event by

$$
C\rho^{-A-m}\varepsilon^{m(d_\gamma-\zeta)}.
$$

Use an $\varepsilon^{2/\alpha}$-net in the compact slope set and an $\varepsilon^2$-net on the part of the unit sphere where $|c_l|\ge L^{-1/2}$, with centers in the respective sets. Together these require $O(\varepsilon^{-2/\alpha-2L})$ points. The resulting probabilities are summable over $N$. Almost surely the maps are uniformly $\alpha$-Hölder in slope by [the convolution estimate (4.2)](04-random.md#eq-rnd-continuity), also for the published input, and Lipschitz in $c$ by (23.5). Thus replacing the parameters by net points changes the map in supremum norm by $O(\varepsilon^2)$. Borel–Cantelli gives

$$
\sigma\{M_\varepsilon>\varepsilon^\zeta\}\le4m\rho
$$

eventually, simultaneously for all these slopes and coefficient vectors.

For any such parameters, restrict $\sigma$ on $K_l$ to the set where $M_\varepsilon\le\varepsilon^\zeta$ for every $N$ past one fixed index. Increasing this starting index exhausts $K_l$ up to a null set since $\sum_N\rho<\infty$. The pushforward of each restriction gives every ball of radius $\varepsilon/2$ mass at most $C h^{-2}\varepsilon^\zeta$. Indeed, partition the torus into $O(h^{-2})$ squares of side at most $h$ and choose one point of the restricted preimage in each occupied square. Its $M_\varepsilon$ bounds that square's contribution. Since $h^{-2}$ grows only polynomially in $N$, the mass distribution principle gives Hausdorff dimension at least $\zeta$ for the image of $K_l$.

Take countable intersections over the two backgrounds, rectangles, packet labels, bounded slope intervals exhausting the line for the baseline, and rational exponents. Each unit vector has at least one eligible rectangle. Letting $\zeta\uparrow d_\gamma$ gives the baseline two everywhere. For each rational $2<t<H(\lambda)$ and every large $r$ some $E_j$ containing $\lambda$ has labels $t,r$. Let $\gamma$ approach $1/(t-1)+1/(2r)$ from above and then let $r\to\infty$. This gives at least $t$, and hence at least $H(\lambda)$. The upper bound from Section 23.4 gives all four dimensions at irrational ratios by the standard dimension inequalities.

At a fixed point of each $K_l$, the variable $\mathcal L h_l=h_l$ has no atom at zero by conditioning on all but the first complex coefficient of the $q=0$ family in the order-zero copy. Thus almost surely no unit vector gives an identically zero $g_c$, since the supports in different rectangles are disjoint. Choose such a realization also in the positive-probability norm event of Section 23.3. The $p_0$ changes in linear readings are homogeneous linear functions of $c\in\mathbb R^{p_0+1}$ because the central steady increment is $R_\lambda g_c$. Their common kernel contains a unit vector. Take that vector and put $g=g_c$. All preceding bounds hold for it. Density of the irrational phase orbit gives the asserted steady closure. The solution from zero converges exponentially to that steady motion. Its closure contains the steady image, and before entering its $\varepsilon$-neighborhood it needs only $O(\varepsilon^{-1}\log(1/\varepsilon))$ additional covering balls by bounded speed, as in [Section 6](06-audit.md). This proves Theorem 23.1. ∎

## 23.7 · What the time distribution reveals

There is a further distinction between the dimension of the support and what a typical short observation sees. Write $\mu^0_\lambda$ and $\mu_\lambda$ for the two steady time laws, the pushforwards of $\sigma$ at an irrational ratio. For each recorded irrational $\lambda$ one has

$$
\sup_{B\ {\rm Borel}}|\mu_\lambda(B)-\mu^0_\lambda(B)|\le \sigma(W)
$$

by coupling at the same phase. The right side can be made arbitrarily small. Yet at each recorded irrational ratio with $H(\lambda)>2$ the modified law can simultaneously have **two different local dimensions on sets of positive mass**, namely $2$ and $H(\lambda)$.

Indeed, for each recorded irrational ratio and both backgrounds reserve a small closed patch of positive area where the original map is a $C^1$ embedding with Lipschitz inverse, using the rank argument of [Theorem 6.1](06-audit.md#thm-published-audit). One can choose the rectangles of Section 23.2 to avoid all these patches by first choosing an interior point of $W$ and picking each regular patch away from that point. On each reserved patch the restricted image law has local dimension two almost everywhere by the two Lipschitz bounds. For any restriction with pushforward $\nu\le\mu_\lambda$, differentiation of measures gives $\nu(B(x,r))/\mu_\lambda(B(x,r))\to d\nu/d\mu_\lambda(x)>0$ for $\nu$-almost every $x$. Thus its local dimension transfers to the full law there.

On an eligible $K_l$ the exhausting restrictions of Section 23.6 give lower local dimension at least $H(\lambda)$ almost everywhere for the pushforward of that patch, by the same differentiation argument applied to the full law and countably many exponents. Conversely, the flow and transverse bounds in Section 23.4 place a phase rectangle of area at least $c_u r^u$ inside the preimage of every radius-$r$ ball centered on the image, for each rational $H(\lambda)<u<5/2$ and all sufficiently small $r>0$. At the endpoint use $u=5/2$. Hence the upper local dimension is at most $H(\lambda)$. The two positive-mass sets follow. In particular exact dimensionality of the entire law in [Theorem 9.1](09-spectrum.md#thm-spectrum) does not carry over to this localized construction.

## 23.8 · Scope of the obstruction

A deterministic adaptive experiment that terminates after finitely many such queries on the published profile faces the same ambiguity. Apply the theorem to its realized finite list of arcs and linear measurements. The equal answers force the same next query at each step and the same stopping decision. For experiments from a prescribed initial state include the whole interval between initialization and the last reading.

The alternative profile can depend on the design. A single infinite forward input record at a known irrational ratio and phase determines a continuous profile on the dense phase orbit and hence everywhere. Nor does the proof allow arbitrary nonlinear global measurements or impose a fixed finite Fourier model. The obstruction concerns exact identification over a Hölder class. The [observation bounds of Section 12](12-observation.md) instead quantify the time needed in a specified family.

For comparison, J.-P. Eckmann and D. Ruelle, [*Fundamental limitations for estimating dimensions and Lyapunov exponents in dynamical systems*](https://doi.org/10.1016/0167-2789(92)90023-G), *Physica D* **56** (1992), 185–187, study a finite-sample limitation for correlation dimension estimates. Theorem 23.1 concerns equality of **continuous records** and the dimensions of trajectory closures. It uses no sampling rate, noise model or particular estimation algorithm. We make no claim of priority for finite-data obstructions in general.

---

[← Infinite memory](22-memory.md) · [Article contents](README.md) · [Packing criterion →](24-criterion.md)
