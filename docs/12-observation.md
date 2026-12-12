# 12. Resolving a whole Cantor set and timing the observation

[Article contents](README.md) · Section 12 of 19

How small a feature must we resolve to distinguish a frequency ratio in a Cantor set from one in a nearby gap? How long must a *single* trajectory run to show that feature? The two questions have different answers. Distance to the Cantor set controls the covering exponent. Continued fractions of the actual frequency ratio also enter the observation time.

Take the base-eight example of [Corollary 4.4](04-random.md#cor-positive-cantor). Denote distance to its Cantor set by $\delta$. To leading powers the number of balls of radius $\varepsilon$ needed to cover the phase image is

$$
\min\{\varepsilon^{-11/5},\ \delta^{-1/6}\varepsilon^{-2}\}.
$$

Thus the crossover occurs at $\varepsilon=\delta^{5/6}$ on logarithmic scales. At a fixed irrational ratio in the Cantor set the lower time exponent is $6/5$. The upper time exponent can be read from its convergent denominators. We prove both assertions with uniform error bounds below.

## 12.1 · A joint covering law

Use [the series (4.1)](04-random.md#eq-rnd-profile) with $1/2<\alpha<1$ and a nonempty compact $E\subset[1,2]$ which is Ahlfors $d$-regular, $0<d<2(1-\alpha)$. Thus some probability measure on $E$ gives each ball centered on $E$ of radius $0<r\le1$ mass between $c r^d$ and $C r^d$. Set $\beta=\alpha+d/2$, so $d<\beta<1$. For $\lambda\in[1,2]$ put

$$
\begin{aligned}
\delta&=\operatorname{dist}(\lambda,E),\qquad L=\log(1/\varepsilon),\qquad
\Psi(\varepsilon)=\sqrt{L\log L},\\
M=M_\lambda(\varepsilon)&=
\min\{\varepsilon^{-1/\beta},\ \delta^{\beta-1}/\varepsilon\},\\
F_\lambda(\varepsilon)&=\varepsilon/M
=\varepsilon^2\max\{\varepsilon^{1/\beta-1},\ \delta^{1-\beta}\}.
\end{aligned}
$$

At $\delta=0$ the first entry defines $M$. Throughout, $\varepsilon$ is sufficiently small. $N_\varepsilon$ counts Euclidean covering balls and $S_\lambda$ is the [phase image](01-system.md#eq-response). For irrational ratios $S_\lambda$ is the closure of any stationary trajectory. At rational ratios our covering statement concerns the full phase image only.

<a id="thm-cantor-cover"></a>

### Theorem 12.1 · Uniform resolution across all gaps

Almost surely one choice of the Fourier coefficients works simultaneously for every $\lambda\in[1,2]$ and every sufficiently small $\varepsilon>0$, with

<a id="eq-observe-1"></a>

$$
e^{-C\Psi(\varepsilon)}\,M/\varepsilon
\ \le\ N_\varepsilon(S_\lambda)\ \le\ C M/\varepsilon .
\tag{12.1}
$$

The same result holds for the computably selected coefficients of [Section 10](10-explicit.md) for its regular Cantor examples, using the additional tests specified there. Constants can depend on the input. All estimates survive any fixed positive rescaling of the input that keeps the solution in the central branch.

In particular, writing $t=\log(1/\delta)/L$ with $t=\infty$ on $E$,

$$
\frac{\log N_\varepsilon(S_\lambda)}{L}
=2+\min\{1/\beta-1,\ (1-\beta)t\}
+O\left(\sqrt{\frac{\log L}{L}}\right).
$$

This distinguishes, for example, $\delta\le\varepsilon^{1/\beta}$ from $\delta\ge\varepsilon^{1/\beta-\eta}$ for any fixed $0<\eta<1/\beta$ at sufficiently fine scales. These are sharp joint exponents. The error in (12.1) does not give a constant-factor transition window or a numerical threshold for one finite experiment.

### Upper bound

Write $q=2^n$. The integer set $P_n$ of Section 4 has size $\asymp q^d$, and any interval of length $R\ge1$ contains at most $C R^d$ of its members. Indeed, divide the integers into three residue classes modulo three. Within a class, witnesses in $E$ for distinct grid cells are at least $2/q$ apart. Comparing their disjoint balls of radius $1/(2q)$ with a containing ball gives the local estimate. The grid cover and the upper mass bound give the global lower estimate.

For each $k\ge1$ we have

$$
\sum_{p\in P_n}(1+|p+k+\lambda q|)^{-1}\le C .
$$

This follows by summing $O(R^{d-1})$ over doubling radii from one. If $q\delta\ge 4$ and $k\le q\delta/2$, the denominators are at least $q\delta/4$, so the sum is $O((q\delta)^{d-1})$. The contribution of larger $k$ decays exponentially after multiplication by the weights $2^{-k}$. Hence by [the transfer vector (4.3)](04-random.md#eq-rnd-v), for the response block $U_{\lambda,n}$,

$$
\|U_{\lambda,n}\|_\infty
\le C q^{-\beta}(1+q\delta)^{d-1}/n.
$$

A vertical phase increment of size $v$ costs at most this bound times $\min(2,q|v|)$ up to a constant, by the trigonometric Bernstein inequality. Ignoring the detuning factor and summing at the split $q=1/|v|$ gives $O(|v|^\beta)$. For $\delta>0$ the sum of vertical derivative bounds up to $q=1/\delta$ is $O(\delta^{\beta-1})$. Beyond that split it is bounded by $C\delta^{d-1}\sum_{q>1/\delta} q^{d-\beta}=O(\delta^{\beta-1})$, with dyadic $q$. The low modes satisfy both estimates as well. In particular

<a id="eq-observe-2"></a>

$$
\|U_\lambda(a,b+v)-U_\lambda(a,b)\|
\le C\min\{|v|^\beta,\ \delta^{\beta-1}|v|\}.
\tag{12.2}
$$

The flow derivative is bounded by the equation. Rectangles in flow and vertical coordinates with sides $c\varepsilon$ and $c/M$ therefore prove the upper bound in (12.1).

## 12.2 · Joint small-ball bounds up to the detuning scale

The key to the lower bound is to stop using higher resonant frequencies once the detuning exceeds the transverse difference. We also let the number of pairs grow with the scale to keep the losses subpolynomial.

Work before the final rescaling. At integer level $j$ define

$$
\varepsilon=2^{-j},\quad
\rho=(j+1)^{-2},\quad
h=2^{-\lceil\sqrt{j\lceil\log_2(j+1)\rceil}\rceil},\quad
m=\left\lfloor c_0\sqrt{j/\log(j+1)}\right\rfloor .
$$

Here $c_0>0$ is a sufficiently small fixed constant. We only use large $j$. For $m$ pairs $\theta_i=(a_i,b_i)$, $\theta'_i=(a'_i,b'_i)$ of phases, suppose the first angles $a_i$ are pairwise at circular distance at least $\rho$ and each pair is at distance at most $h$ in the torus maximum norm. With short signed differences put

$$
s_i=a_i-a'_i,\quad r_i=b_i-b'_i-\lambda s_i,\quad
w_i=\max(\delta,|r_i|),\quad
t_i=\max\{|s_i|,\ |r_i|w_i^{\beta-1}/10\}.
$$

Use zero for the transverse term at $r_i=0$. Uniformly for $\lambda\in[1,2]$, with $u=6\varepsilon$,

<a id="eq-observe-3"></a>

$$
\mathbb P\{\|U_\lambda(\theta_i)-U_\lambda(\theta'_i)\|\le u
\text{ for every }i\}
\le \exp(Cm^2\log(j+1))
\prod_{i=1}^m \min(1,u^3/t_i^3).
\tag{12.3}
$$

A zero denominator contributes one.

**Proof.** Retain indices with $t_i>u$. As in [Lemma 4.2](04-random.md#lem-rnd-separated), use the low family for $t_i=|s_i|$. Otherwise write $v_i=\min(w_i,3h)$ and choose a dyadic $q=2^n$ in $[1/v_i,2/v_i)$. A nearest point of $E$ to $\lambda$ supplies a $p\in P_n$ with $|\xi|=|p+\lambda q|\le q\delta+1/2$. Here $|r_i|\le3h$ and $|r_i|\le v_i$, so $q|r_i|\le2$. Also $n\ge6m$ eventually. Since $|r_i|^\beta/10\ge t_i>u$, we have $n\le Cj$. The block amplitude from (4.1) satisfies

$$
b_n q|r_i|\ge c q^{1-\beta}|r_i|/n
\ge c t_i/j.
$$

The phase difference in this family is $q r_i+\xi s_i$ modulo $2\pi$. Its correction is small because

$$
\frac{|\xi s_i|}{q|r_i|}
\le (\delta+v_i/2)w_i^{\beta-1}/10\le 3/20 .
$$

The resulting chord length is at least $c q|r_i|$, including when $q|r_i|$ is very small.

Here are the conditioning estimates for the interpolation in Lemma 4.2. Expose the first $6m$ complex variables of each chosen family, counting a family only once. Use that lemma's polynomials $P_{i,\nu}=z(z-z_i)^\nu H_i(z)$, where $z_i=e^{ia_i}$ and $H_i$ vanishes to order at least three at both endpoints of all other retained pairs. Specifically it is the product of those cubic factors, so its coefficient sum in absolute value is at most $2^{6m}$ and $|H_i(z_i)|\ge(c\rho)^{6(m-1)}$. If fewer pairs are retained, the degree decreases. The jet matrices from the lemma have entries bounded by $\exp(Cm)$, and their triangular diagonals give inverse norms at most $\exp(C_1 m\log(j+1))$ by the determinant bound.

For the low family, after division by $s_i$ the jet difference has error at most $\exp(Cm)h$ by Taylor's formula. For the high family, remove the common invertible matrix $T_\xi$ from Lemma 4.2 and divide by the phase chord. The error in replacing the second jet by the first is at most

$$
\exp(Cm)\frac{|s_i|}{q|r_i|}
\le \exp(Cm)v_i w_i^{\beta-1}
\le \exp(Cm)(3h)^\beta .
$$

Both errors times the unperturbed inverse norm tend to zero when $c_0$ is sufficiently small. This choice uses only the jet estimates, independent of $\xi$.

Finally we bound the cost of large detuning in $T_\xi$. Its entries and those of its inverse are polynomially bounded in $1+|\xi|$ by the constant nonzero determinant. The factors $2^k D(i(\xi+k))$ converting polynomial coefficients to variables, $1\le k\le6m$, are bounded by $C2^{6m}(1+|\xi|+6m)^3$. Since $|\xi|\le C/h$ (bounded when $v_i=w_i$), these costs are at most $\exp(C_{c_0}m\log(j+1))$. Including the amplitude bound above gives a real right inverse of this same order for the retained differences normalized by $t_i$. The jet polynomials vanish on the other pairs even when the families coincide.

There are at most $3m$ real output rows and $12m^2$ real input columns. The product of singular values and Cauchy–Binet give a square full-row minor of determinant in absolute value at least $\exp(-Cm^2\log(j+1))$. Condition on all coordinates outside this minor and use bounded density on the remaining cube, as in Lemma 4.2. This gives (12.3). ∎

## 12.3 · Simultaneous lower bound

For one pair, the change to $(s,r)$ has Jacobian one. On $t\le x$ we have $|s|\le x$ and

$$
|r|\le C\max\{x^{1/\beta},x\delta^{1-\beta}\}.
$$

Thus the sublevel area is at most $C F_\lambda(x)$. Since $F_\lambda(2^k x)\le 2^{k(1+1/\beta)} F_\lambda(x)$ and $1+1/\beta<3$, summing doubling shells yields

$$
\int\min(1,(6\varepsilon/t)^3)\,ds\,dr\le C F_\lambda(\varepsilon).
$$

For the net $\mathcal L_j=[1,2]\cap 2^{-3j}\mathbb Z$ use [the tests (10.1)–(10.2)](10-explicit.md#eq-off-test) with normalized Haar area in all $2m$ phases. Put $\chi(x)=\min(1,\max(0,2-x))$ for $x\ge0$. At each $\lambda\in\mathcal L_j$ integrate

$$
\begin{aligned}
&\prod_{i<l}\big(1-\chi(|a_i-a_l|_{\mathbb T}/\rho)\big)\\
&\quad{}\cdot\prod_i
\chi(2\|\theta_i-\theta'_i\|_\infty/h)
\chi\left(\frac{\|U_\lambda(\theta_i)-U_\lambda(\theta'_i)\|}{3\varepsilon}\right).
\end{aligned}
$$

Divide this integral by $F_\lambda(\varepsilon)^m$ and sum over $\mathcal L_j$ to obtain $H'_{jm}$. By (12.3), the shell estimate and Tonelli's theorem,

$$
\mathbb E H'_{jm}\le 2^{3j+1}\exp(Cm^2\log(j+1)).
$$

In particular $H'_{jm}\le \exp(C'j)$ eventually almost surely by Markov's inequality and Borel–Cantelli. The same bound follows directly from the [deterministic test guarantee (10.4)](10-explicit.md#eq-bit-bound). The response before scaling is uniformly Hölder in the slope with exponent $\alpha$ by [equation (4.2)](04-random.md#eq-rnd-continuity), using the input regularity proved in Section 4 or ensured by the deterministic selection.

For each net point call a phase bad if the normalized area of phases within $h/2$ of it whose responses differ by at most $3\varepsilon$ exceeds

$$
B_\lambda=F_\lambda(\varepsilon)\exp(Kj/m).
$$

If the bad phases had area greater than $1/2$, one could choose $m$ of them separated in first angle by at least $2\rho$ with product area at least $4^{-m}$. Indeed each successive choice discards strips of total area at most $4m\rho=o(1)$. On these tuples the separation factors are one. Counting the partner phases on which the other cutoffs are also one would give $H'_{jm}\ge4^{-m}\exp(Kj)$, impossible for fixed $K>C'+2$ and large $j$.

Every $\lambda\in[1,2]$ has a net point $\lambda'$ within $\varepsilon^3$. Their response maps differ by at most $C\varepsilon^{3\alpha}\le\varepsilon$. Also $F_{\lambda'}(\varepsilon)\le C F_\lambda(\varepsilon)$ since the distance function is Lipschitz and $\varepsilon^3\le\varepsilon^{1/\beta}$. Push forward the area on the good phases for $\lambda'$ by $U_\lambda$. The resulting measure has mass at least $1/2$. Partition the torus into $O(h^{-2})$ squares of side at most $h/2$. In each square, good phases mapping into one ball of radius $\varepsilon/2$ differ in their responses at $\lambda'$ by at most $3\varepsilon$. Choosing any one of these good phases bounds the mass from this square by $B_{\lambda'}$. Consequently the ball has mass at most

$$
C h^{-2} B_{\lambda'}\le F_\lambda(\varepsilon)\exp(C\Psi(\varepsilon)).
$$

This proves the lower bound by summing over a cover. Consecutive dyadic radii change $M$ by bounded factors, and the same holds for any fixed rescaling of radii. Monotonicity then gives (12.1) at all sufficiently fine resolutions, also after scaling the linear response into the central branch. ∎

## 12.4 · Observation time and arithmetic

Fix an irrational $\lambda\in[1,2]$. As in [Section 5.4](05-crossover.md#cor-crossover-time), let $T=T_{\lambda,\theta}(\varepsilon)$ be the time until a stationary trajectory starting at phase $\theta$ is $\varepsilon$-dense in $S_\lambda$. Write $q_k$ for the denominators of the continued-fraction convergents of $\lambda$ and $Q_\lambda(y)$ for the first such denominator at least $y$.

<a id="thm-cantor-time"></a>

### Theorem 12.2 · Filling time for every irrational ratio

For the realizations above, simultaneously in every irrational $\lambda\in[1,2]$ and every initial phase, we have

<a id="eq-observe-4"></a>

$$
e^{-C\Psi} Q_\lambda(M e^{-C\Psi})
\quad\le T \le\quad
2\pi Q_\lambda(CM).
\tag{12.4}
$$

For each fixed irrational ratio, with limits as $\varepsilon\downarrow0$,

<a id="eq-observe-5"></a>

$$
\begin{aligned}
\liminf\frac{\log T}{\log M}&=1,\\
\limsup\frac{\log T}{\log M}&=
\limsup_{k\to\infty}\frac{\log q_{k+1}}{\log q_k}.
\end{aligned}
\tag{12.5}
$$

On $E$, multiply these exponents by $1/\beta$ to obtain time exponents relative to $\log(1/\varepsilon)$. Outside $E$ the multiplier is one. In particular for the base-eight construction, any member with bounded partial quotients has $T=\varepsilon^{-6/5+o(1)}$. The upper exponent in (12.5) is allowed to be infinite.

**Proof.** At a target first angle the first $q$ returns of a trajectory sample second angles within $3\pi/q$ of every target second angle, by the convergent grid argument of [Corollary 5.2](05-crossover.md#cor-crossover-time). Taking $q\ge C M$ makes the state error at most $\varepsilon$ by (12.2), proving the upper estimate.

For the lower estimate take consecutive denominators $q,Q$ and a numerator $p$ with $|\lambda-p/q|\le1/(qQ)$. During a segment of length $T$ each phase can be written

$$
\theta+t_0(1,\lambda)+(0,2\pi l\lambda)
\pmod{2\pi},\qquad
0\le t_0<2\pi,\quad 0\le 2\pi l\le T .
$$

Its last displacement differs vertically by at most $T/(qQ)$ from one of the $q$ grid shifts $2\pi lp/q$. Thus the segment lies in $q$ phase strips of flow length $2\pi$ and vertical width $2T/(qQ)$. Cover each in flow steps $c\varepsilon$ and vertical steps $c/M$. Using (12.2) and the bounded speed, the response segment needs at most

$$
C\varepsilon^{-1}(q+MT/Q)
$$

balls of radius $\varepsilon$. If the segment is $\varepsilon$-dense these balls enlarged to radius $2\varepsilon$ cover $S_\lambda$. By (12.1),

$$
q+MT/Q\ge M\exp(-C_1\Psi).
$$

Choose $Q=Q_\lambda(M e^{-C\Psi})$ with $C>C_1+1$ and $q$ its predecessor. The threshold tends uniformly to infinity since $M\ge1/\varepsilon$. The $q$ term is now negligible, proving (12.4).

Finally $\Psi=o(\log M)$ and $M$ takes all sufficiently large values continuously as resolution varies. The lower estimate gives lower exponent at least one, and choosing $M=q_k/C$ in the upper estimate gives equality. If $q_k<CM\le q_{k+1}$, the upper estimate bounds the upper exponent by the right side of (12.5). In the reverse direction choose

$$
M=q_k\exp\left(K\sqrt{\log q_k\log\log q_k}\right)
$$

with $K$ sufficiently large. Since $L\le\log M$, the lower threshold $M e^{-C\Psi}$ then exceeds $q_k$. Hence $T\ge e^{-C\Psi}q_{k+1}$ while $\log M\sim\log q_k$. This proves (12.5), also for unbounded ratios of logarithms. ∎

### Corollary 12.3 · Typical members of the Cantor set

For almost every $\lambda$ under the Ahlfors regular probability measure on $E$, and every initial phase,

$$
T_{\lambda,\theta}(\varepsilon)=\varepsilon^{-1/\beta+o(1)}.
$$

In particular the exponent is $6/5$ for almost every choice of the free binary digits of the base-eight example with equal independent probabilities.

**Proof.** Fix $\eta>0$. Distinct reduced fractions with denominators $R\le q<2R$ are separated by at least $1/(4R^2)$. Only $O(R^{2d})$ of them can lie within $R^{-2-\eta}$ of $E$ for large $R$. Indeed, nearest points in $E$ are then separated by at least $1/(8R^2)$ and disjoint balls about them have mass at least $c R^{-2d}$. The total mass within $R^{-2-\eta}$ of these fractions is at most $C R^{-d\eta}$. This is summable for dyadic $R$. Thus almost surely $|\lambda-p/q|\ge q^{-2-\eta}$ for every sufficiently large reduced denominator. The rationals themselves have measure zero. For convergents this implies $q_{k+1}\le q_k^{1+\eta}$ eventually. Apply (12.5) and let $\eta$ decrease to zero along a countable sequence. ∎

The time estimates concern the exact stationary solution. A bounded speed permits sampling an $\varepsilon/2$-dense segment at time steps of order $\varepsilon$. Numerical integration error and finite Fourier truncation require separate controls. A finite truncation has a smooth phase map and cannot establish the limiting exponent on $E$.

---

[← Switching in Chua’s circuit](11-switching.md) · [Article contents](README.md) · [Volume bounds →](13-volume.md)
