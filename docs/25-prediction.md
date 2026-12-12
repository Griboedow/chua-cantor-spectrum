# 25. How fast can any predictor learn the next reading?

[Article contents](README.md) · Section 25 of 25

An observer knows the drive, the equation and the sampling step. Only the two initial angles are hidden. The observer sees $m$ exact, equally spaced voltage readings and predicts the next one. How much does allowing arbitrary nonlinear prediction buy over a linear rule?

For a variant of the signal in [Section 21](21-delays.md), both kinds of prediction have the **same sharp exponential rate**. The rate holds for one fixed signal at every sampling step. It even describes the worst case over the hidden angles. A gap around zero frequency can double the range of steps that allow exponential prediction.

## 25.1 · The signal and the prediction problem

Use the central steady solution of [equation (1.1)](01-system.md#eq-chua) at $\varphi=(1+\sqrt5)/2$. Fix a lower frequency cutoff $\alpha=0$ or $\alpha=1/4$. For $n\ge8$ and integers $|\ell|\le n^2$ put

$$
Q_n=4\cdot 2^n,\qquad q_{n\ell}=Q_n+4\ell,\qquad
P_{n\ell}=\{p\in\mathbb Z\mid \alpha\le p+\varphi q_{n\ell}\le2\}.
$$

Choose independent complex Gaussians $Z_{n\ell p}$ with independent standard real and imaginary parts. Form

$$
\begin{aligned}
F(a,b)&=\cos a+\cos(2a)+\cos b\\
&\quad+\operatorname{Re}\sum_{n\ge8}n^{-5}
\sum_{|\ell|\le n^2}\sum_{p\in P_{n\ell}}
Z_{n\ell p}\,e^{i(pa+q_{n\ell}b)} .
\end{aligned}
\tag{25.1}
$$

The expected absolute coefficient sum is finite by $\sum n^2 n^{-5}<\infty$. After fixing a realization, drive the third channel by $f=cF$ with $c>0$ small enough for [central confinement](01-system.md#eq-response). Write $x_\theta(t)$ for the first coordinate of the steady response at initial phase $\theta=(a,b)$. The multiplier on a mode of frequency $\nu=p+\varphi q$ is $H(\nu)=1.4/D(i\nu)$, bounded above and bounded away from zero on $[-2,2]$.

This construction retains [Theorem 21.1](21-delays.md#thm-delays). Indeed the interpolation labels of Section 21.2 remain present in every sufficiently large block. The chord estimate of Section 21.3 still holds since $n^2/2^n\le1/4$ for $n\ge8$. On each shell $1\le Q_n|r|<2$ the new amplitude satisfies $n^{-5}\ge c_\gamma |r|^\gamma$ for every $\gamma>0$. These facts give the same rapid characteristic function decay for every finite jet and distinct time pattern. The detuning and rank arguments use absolute summability and the same restrictions on the vertical indices. In particular every finite sequence of distinct readings has a smooth compactly supported density under Haar initial phase.

[Theorem 21.3](21-delays.md#thm-delay-distributions) also carries over. For all sufficiently large $n$ we have $n^{-5}\ge e^{-\sqrt n}$, so the selected label in Section 21.5 gives at least the same variance lower bound. Its estimate (21.7) and the subsequent arguments for compactly supported distributions and phase fibers apply unchanged. Thus almost every finite record still leaves a set of possible initial phases of Hausdorff dimension two. The quantitative prediction theorem below concerns (25.1) specifically. It uses both the larger blocks and their slower amplitude decay.

For $h>0$ and normalized Haar phase $\theta$ define $X_j=x_\theta(jh)$ and $Y_m=(X_0,\dots,X_{m-1})$. We consider the best root mean square error $R_m$ and the best worst-case error $W_m$,

$$
\begin{aligned}
R_m(h)&=\inf_B\big(\mathbb E_\theta |X_m-B(Y_m)|^2\big)^{1/2},\\
W_m(h)&=\inf_B\sup_{\theta\in\mathbb T^2}|X_m-B(Y_m)|.
\end{aligned}
$$

Each infimum runs over Borel functions $B:\mathbb R^m\to\mathbb R$ which may depend on the entire fixed drive, $h$ and $m$. No average over the choice of drive enters the prediction problem. Put

$$
[l_h,u_h]=\{\cos(h\nu)\mid \alpha\le\nu\le2\},\qquad
A_h=\sqrt{(u_h-l_h)/2},\qquad s_m=\sqrt{m\log(m+1)} .
$$

<a id="thm-prediction"></a>

### Theorem 25.1 · Sharp prediction exponent

For either choice of $\alpha$, almost every realization of (25.1) has the following properties simultaneously for every $h>0$. On each compact interval $J\subset(0,\infty)$ there is a constant $C_J\ge1$ such that, for $h\in J$ and $m\ge2$,

$$
A_h^m e^{-C_J s_m}\le R_m(h)\le W_m(h)\le C_J A_h^m .
\tag{25.2}
$$

A linear rule attains the upper estimate. Consequently $R_m(h)^{1/m}$ and $W_m(h)^{1/m}$ both converge locally uniformly to $A_h$, and the same holds if the infima are restricted to linear predictors. Moreover for every $\delta>0$ and every Borel predictor,

$$
\mathbb P_\theta\big\{|X_m-B(Y_m)|\le A_h^m e^{-\delta m}\big\}
\le \frac{C_J}{\delta}\sqrt{\frac{\log(m+1)}m}.
\tag{25.3}
$$

Thus even success on a fixed positive fraction of phases cannot sustain a strictly better exponential rate. Constants may depend on the fixed realization and its scaling.

| Frequency cutoff | $A_h$ at $h=1/4$ | Steps with $A_h<1$ |
|---|---:|---|
| $\alpha=0$ | $0.2474039593$ | $0<h<\pi/2$ |
| $\alpha=1/4$ | $0.2454230519$ | $0<h<\pi$ |

For the full band $A_h=\sin(\min(2h,\pi)/2)$. With the central gap, $A_h=1$ exactly when $[h/4,2h]$ contains both an even and an odd multiple of $\pi$. Below $\pi$ the interval misses every even multiple. For $\pi\le h\le4\pi$ it contains $\pi$ and $2\pi$, and for larger $h$ its length exceeds $2\pi$.

The gap also makes the rate **nonmonotone**. For $\pi/2\le h\le8\pi/9$ the minimum cosine is $-1$ and the maximum is $\cos(h/4)$, so $A_h=\cos(h/8)$ decreases. For $8\pi/9\le h\le\pi$ the maximum becomes $\cos(2h)$ and $A_h=-\cos h$ increases to one. Here a longer step can improve the error exponent per reading. At a fixed sample count it also lengthens the observed time window.

Even when $A_h=1$, the worst-case error tends to zero. By compactness, positive integer multiples $kh(1,\varphi)$ return arbitrarily close to zero modulo $2\pi$ (take differences of two close orbit points). For any such $k$ use the single reading $X_{m-k}$ when $m\ge k$. Uniform continuity of the phase map gives arbitrarily small uniform error. The limit $A_h=1$ rules out exponential convergence.

## 25.2 · Monic polynomials and a linear rule

Fix a compact interval $J$ of positive length inside $(0,\infty)$. We may enlarge a singleton to such an interval. Constants denoted by $C_J$ can increase from one bound to the next. The extrema $l_h,u_h$ are Lipschitz in $h$, since the frequencies are bounded. The cosine is nonconstant on every interval of positive length, so $\inf_J A_h>0$.

For a real polynomial $P$ put

$$
M_h(P)=\sup_{\alpha\le\nu\le2}|P(e^{ih\nu})|.
$$

Every real monic polynomial of degree $j$ satisfies $M_h(P)\ge A_h^j$. For $j=0$ this is immediate. For $j\ge1$ take $z=e^{i\vartheta}$. The function $\operatorname{Re}(z^{-j}P(z)^2)$ is a polynomial in $\cos\vartheta$ of degree $j$, with leading coefficient $2^{j-1}(1+P(0)^2)$ from its harmonics of order $\pm j$. On $[l_h,u_h]$ it is bounded in absolute value by $M_h(P)^2$. The Chebyshev extremal inequality on this interval of half-length $A_h^2$ gives $M_h(P)^2\ge(1+P(0)^2)A_h^{2j}$. Indeed the degree-$j$ Chebyshev polynomial $T_j$ has leading coefficient $2^{j-1}$ and alternates between $1$ and $-1$ at $j+1$ points of $[-1,1]$. A polynomial with the same leading coefficient and smaller norm would differ from it by a polynomial of degree less than $j$ with at least $j$ zeros.

Conversely, let $b_h=(u_h+l_h)/2$ and set $P_0=1$. The monic polynomials

$$
P_{2k}(z)=2A_h^{2k}z^k
 T_k\left(\frac{z+z^{-1}-2b_h}{2A_h^2}\right)
 \quad(k\ge1),\qquad
P_{2k+1}(z)=zP_{2k}(z)\quad(k\ge0)
\tag{25.4}
$$

satisfy $M_h(P_j)\le C_J A_h^j$. For even degrees this follows from $|T_k|\le1$ on $[-1,1]$. For odd degrees use the lower bound on $A_h$.

Write $P_j(z)=\sum_{i=0}^j d_{ji}z^i$, with $d_{jj}=1$. The residual $\sum_{i=0}^j d_{ji}X_i$ multiplies each temporal frequency line by $P_j(e^{ih\nu})$. Its absolute value is at most $C_J A_h^j$ times the finite absolute coefficient sum of $x$. Real coefficients give the same bound at negative frequencies. Predicting $X_m$ by $-\sum_{i<m}d_{mi}X_i$ proves the upper bound in (25.2).

Two more consequences will control the density of $Y_m$. For $v\in\mathbb R^m$ write $P_v(z)=\sum_{j=0}^{m-1}v_jz^j$ and $p_m=m(m-1)/2$. Then

$$
\operatorname{vol}_m\{v\mid M_h(P_v)\le1\}\le 2^m A_h^{-p_m},
\qquad |v|\le C_J^m M_h(P_v).
\tag{25.5}
$$

For the volume bound, fix all coefficients of degree greater than $j$. Two admissible choices of $v_j$ differ by at most $2A_h^{-j}$ by applying the monic lower bound to the difference after normalization. In the successive projections to coordinates $j,\ldots,m-1$, each fiber over higher coefficients therefore has length at most $2A_h^{-j}$. Multiplication of these bounds gives the claim.

For the second inequality, $|P_v(e^{i\vartheta})|^2$ is a real polynomial $G_v(\cos\vartheta)$ of degree at most $m-1$. Its supremum on $[l_h,u_h]$ is $M_h(P_v)^2$. In the rescaled variable $(x-b_h)/A_h^2$ the Chebyshev expansion coefficients of $G_v$ have absolute values at most $2M_h(P_v)^2$, by cosine orthogonality. For $-1\le x\le1$ this variable is bounded by a constant depending on $J$. The recurrence $T_{j+1}(t)=2tT_j(t)-T_{j-1}(t)$ bounds the resulting expansion by $C_J^{2m}M_h(P_v)^2$. Parseval on the whole circle proves (25.5).

## 25.3 · Enough frequencies in each block

Every point of $[\alpha,2]$ is within $C/n^2$ of some $\nu=p+\varphi q_{n\ell}$ in block $n$. To see this, choose the largest odd Fibonacci denominator $F_k\le n^2$ of a convergent $F_{k+1}/F_k$ of $\varphi$. Then $F_k\ge c n^2$ since consecutive Fibonacci numbers have ratio at most two and every third one is even. For $0\le\ell<F_k$ the residues of $4\ell F_{k+1}/F_k$ modulo one form a full grid since $\gcd(4F_{k+1},F_k)=1$. Replacing the quotient by $\varphi$ costs at most $4/F_k$ by the convergent inequality. Translate this grid by $Q_n\varphi$ and take integer shifts. Restricting to $[\alpha,2]$ costs at most a constant factor in mesh at the endpoints, by first moving the target inward by one mesh width.

Consequently the block cosines approximate every point in $[l_h,u_h]$ within $C_J/n^2$. Markov's polynomial inequality after rescaling gives

$$
 \sup_{[l_h,u_h]}|G_v'|
 \le (m-1)^2 A_h^{-2}M_h(P_v)^2 .
$$

At a block point nearest a maximizer this bounds the loss. For $N=\lceil C_Jm\rceil$ with $C_J$ sufficiently large, $N\ge8$ and

$$
 \max_{\nu\ \mathrm{in\ block}\ n}|P_v(e^{ih\nu})|
 \ge \tfrac12 M_h(P_v)
 \qquad(n\ge N,\ h\in J).
\tag{25.6}
$$

The linear growth of $N$ in $m$ matters in the next estimate.

## 25.4 · How concentrated can the delay density be?

For this step use the **unscaled linear response** to $F$. Write $\mu_{m,h}$ for the Haar law of $Y_m$ for fixed coefficients and

$$
 \widehat\mu_{m,h}(v)=\int_{\mathbb T^2}
 e^{-iv\cdot Y_m(\theta)}\,d\sigma(\theta),
$$

where $\sigma$ is normalized Haar area. In this subsection $\mathbb E$ averages over Gaussian coefficients.

Partition the fundamental phase square in coordinates $t=a$, $r=b-\varphi a$ into $O(2^N)$ cells of $t$-width at most $1/16$ and $r$-width at most $2^{-N}/4$. For a same-cell pair with $\Delta r\ne0$, take the unique $n$ such that $1\le Q_n|\Delta r|<2$. Then $n\ge N$. For every label in this block,

$$
5/8\le |\nu\Delta t+q_{n\ell}\Delta r|\le21/8
$$

by $|q_{n\ell}/Q_n-1|\le1/4$ and $|\nu|\le2$. Thus the modulus of the difference of the two unit phase factors is bounded below. For

$$
 Z=v\cdot(Y_m(\theta)-Y_m(\theta'))
$$

the contribution to the variance from that label is

$$
 n^{-10}|H(\nu)|^2 |P_v(e^{ih\nu})|^2
 |1-e^{-i(\nu\Delta t+q_{n\ell}\Delta r)}|^2.
$$

This follows by taking the real part against the complex Gaussian with independent unit-variance components. Choose the label in (25.6). Independence now gives $\operatorname{Var}Z\ge c n^{-10}M_h(P_v)^2$.

Cauchy–Schwarz bounds the square of the sum of cell integrals by their number times the sum of squared moduli. Expand each square and use $|\mathbb E e^{-iZ}|=\exp(-\operatorname{Var}Z/2)$. The total pair measure in the $n$-th shell is at most $C2^{-n}$ since the coordinate change has determinant one and the transverse difference lies in intervals of this total length. The excluded pairs with $\Delta r=0$ have zero measure. Thus

$$
 \mathbb E|\widehat\mu_{m,h}(v)|^2
 \le C2^N\sum_{n\ge N}2^{-n}
 \exp\big(-c n^{-10}M_h(P_v)^2\big).
\tag{25.7}
$$

For any $d>0$, homogeneity of the norm $M_h(P_v)$ gives

$$
 \int_{\mathbb R^m} e^{-d M_h(P_v)^2}\,dv
 =\operatorname{vol}_m\{M_h(P_v)\le1\}\,
 \Gamma(1+m/2)d^{-m/2}.
$$

With $d=c n^{-10}$ the extra power is $n^{5m}$. For integers $k\ge1$, $\sum_{n\ge1}2^{-n}n^k\le(Ck)^{k+1}$, for instance by maximizing $2^{-n/2}n^k$ and summing $2^{-n/2}$. Using (25.5) and $N=O_J(m)$ proves

$$
 \mathbb E\int_{\mathbb R^m}|\widehat\mu_{m,h}(v)|^2\,dv
 \le A_h^{-p_m}(C_Jm)^{C_Jm}.
\tag{25.8}
$$

### Every sampling step for one realization

We need control of the supremum over $h$ before choosing the drive. The bound (25.8) also holds for $\partial_h\widehat\mu_{m,h}$. To check this, differentiation of the integrand introduces the factor $-iY$, where

$$
 Y=\sum_{j=0}^{m-1} jv_j x_\theta'(jh).
$$

All time frequencies are bounded and the absolute coefficient sum has finite second moment by the triangle inequality in $L^2$. Thus differentiation is justified and $\|Y\|_{L^2}\le C m^{3/2}|v|$ uniformly in $\theta,h$. Write $Y'$ for the corresponding factor without $-i$ at $\theta'$. The three variables $Y,Y',Z$ are jointly Gaussian, possibly with nonzero means. Differentiating their joint characteristic function gives

$$
\begin{aligned}
\mathbb E[YY'e^{-iZ}]
&=\mathbb E[e^{-iZ}]\big[
\operatorname{Cov}(Y,Y')\\
&\qquad+(\mathbb E Y-i\operatorname{Cov}(Y,Z))
(\mathbb E Y'-i\operatorname{Cov}(Y',Z))\big].
\end{aligned}
$$

By Cauchy–Schwarz its modulus is at most $C m^3|v|^2(1+\operatorname{Var}Z)e^{-\operatorname{Var}Z/2}$. Absorb the variance factor by weakening the exponential to $e^{-\operatorname{Var}Z/4}$. The same cell argument as in (25.7) applies, with the extra factor $C m^3|v|^2$. By (25.5) we may replace $|v|^2$ by $C_J^{2m}M_h(P_v)^2$. Differentiating the radial integral in $d$ shows that this last squared norm costs just $m/(2d)=O(mn^{10})$. The resulting sum is still bounded as in (25.8), after increasing $C_J$.

The function $\log A_h$ is Lipschitz on $J$. Apply the one-dimensional Sobolev bound $\sup_J |g|^2\le C_J\int_J(|g|^2+|g'|^2)\,dh$ to $g(h)=A_h^{p_m/2}\widehat\mu_{m,h}(v)$. Differentiation of the weight introduces a relative factor $O_J(m^2)$ almost everywhere. Integrating over $v$ and taking expectation gives

$$
 \mathbb E\int_{\mathbb R^m}
 \sup_{h\in J}\big(A_h^{p_m}|\widehat\mu_{m,h}(v)|^2\big)\,dv
 \le (C_Jm)^{C_Jm}.
$$

By Markov's inequality and Borel–Cantelli the random integral is at most $e^m$ times this bound for all sufficiently large $m$ almost surely. Each of the remaining integrals is finite almost surely by the same expectation estimate. Intersect these events for $J=[1/k,k]$, $k\ge2$ an integer, and with the probability-one event of Section 25.1. Plancherel now gives the Haar densities $\rho_{m,h}$ of one fixed realization the bound

$$
 \log\|\rho_{m,h}\|_2^2
 \le -p_m\log A_h+O_J(m\log(m+1)).
\tag{25.9}
$$

It holds for every $m\ge1$ and locally uniformly in $h>0$. Rescaling the drive by $c$ multiplies the squared density norm by $c^{-m}$, which leaves (25.9) valid.

## 25.5 · From joint density to one-step error

Use the scaled signal from now on. Write $\mathcal H_m=-\int\rho_{m,h}\log\rho_{m,h}$ for differential entropy, with natural logarithms. All these entropies are finite by compact support and (25.9). Jensen's inequality gives $\mathcal H_m\ge-\log\|\rho_{m,h}\|_2^2$. For the reverse bound apply the triangular linear transformation that takes $X_0,\ldots,X_{m-1}$ to the residuals of orders $0,\ldots,m-1$ in Section 25.2. Its determinant is one. The transformed support lies in a box of side lengths at most $2C_J A_h^j$, $0\le j<m$, and entropy is bounded above by the logarithm of its volume. Consequently

$$
 p_m\log A_h-O_J(m\log(m+1))\le\mathcal H_m
 \le p_m\log A_h+O_J(m).
$$

By stationarity and the fact that conditioning reduces entropy, the increments $c_m=\mathcal H_{m+1}-\mathcal H_m$ are nonincreasing. They are the conditional entropies of $X_m$ given $Y_m$. Hence for $k=\lceil s_m\rceil$,

$$
 \begin{aligned}
 c_m&\ge(\mathcal H_{m+k}-\mathcal H_m)/k\\
 &\ge\big(m+(k-1)/2\big)\log A_h
       -O_J((m+k)\log(m+k+1)/k)\\
 &\ge m\log A_h-O_J(s_m).
 \end{aligned}
\tag{25.10}
$$

The conditional Gaussian maximum-entropy bound and Jensen's inequality give $c_m\le\frac12\log(2\pi e R_m(h)^2)$, since the conditional mean minimizes mean square loss. This proves the remaining part of (25.2).

For (25.3) condition on $Y_m$. By (25.4) the possible values of $X_m$ lie in an interval of length at most $2C_J A_h^m$ around the linear prediction, with $C_J\ge1$. Split the conditional law according to whether the error of the proposed rule $B$ is at most $A_h^m e^{-\delta m}$. On success its support has length at most $2A_h^m e^{-\delta m}$. The binary choice has entropy at most $\log 2$. Using the two length bounds for the conditional entropies and averaging over $Y_m$ gives, for the overall success probability $p$,

$$
 c_m\le \log 2+\log(2C_J A_h^m)-p\delta m.
$$

Comparison with (25.10) proves (25.3). ∎

## 25.6 · Predicting farther ahead

<a id="cor-horizon"></a>

### Corollary 25.2 · Growing forecast horizons

Let $r_m$ be any sequence of positive integers with $r_m/m\to0$. Given $X_0,\ldots,X_{m-1}$, predict $X_{m+r_m-1}$. The root limits in Theorem 25.1 are unchanged, for both losses and both classes of rules. In particular one may ask for the reading a growing number of steps into the future.

**Proof.** Write $r=r_m$, $D=m+r-1$. Supplying the intervening readings can only help, so the lower bound is $R_D(h)$ from (25.2). For an explicit rule, divide

$$
z^D=P_m(z)Q(z)+S(z),\qquad \deg S<m .
$$

Use the coefficients of $S$ to predict from the available readings. All roots $w_i$ of $P_m$ have modulus at most one. Indeed (25.4) pairs the roots of $T_k$ with points of $[l_h,u_h]$, each giving two conjugate unit roots, with one additional zero for odd degree. At infinity,

$$
\frac{z^D}{P_m(z)}=z^{r-1}\prod_{i=1}^m(1-w_i/z)^{-1}.
$$

The polynomial part is $Q$. The coefficient of $z^{r-1-j}$ is a sum of $\binom{m+j-1}{j}$ products of modulus at most one. On the unit circle this gives $|Q|\le\binom{m+r-1}{r-1}$. The error multiplier is $P_m Q$, so the uniform error is at most

$$
C_J A_h^m \binom{m+r-1}{r-1}.
$$

The binomial coefficient has logarithm $o(m)$ by the bound $\binom{D}{k}\le(eD/k)^k$ for $k\ge1$. Since $D/m\to1$ and $\inf_J A_h>0$, the two bounds give the same locally uniform root limit. ∎

**Individual phases.** Fix $h$, the horizon sequence and any sequence of Borel predictors. For Haar-almost every phase the limsup of the absolute error to power $1/m$ is at least $A_h$. Indeed apply (25.3) at $D$ to a predictor ignoring the intervening readings. For every fixed $0<b<A_h$, $b^m\le A_h^D e^{-\delta D}$ for some $\delta>0$ and all large $m$. Along $m=2^k$ the probabilities of beating $b^m$ are summable. Use Borel–Cantelli and a countable sequence $b\uparrow A_h$. The constructed linear rules attain this limsup, and along these dyadic sample counts their error to power $1/m$ actually converges to $A_h$ for almost every phase. The exceptional phases can depend on the rules and the sampling step.

## 25.7 · Relation to classical prediction

The geometry of spectral arcs already enters classical linear prediction. [Babayan and Ginovyan, *Asymptotic behavior of the prediction error for stationary sequences*, Sections 5.1 and 5.3](https://arxiv.org/abs/2210.06603) survey Rosenblatt's result and extensions. In particular their Theorem 5.3 gives the root limit for the best linear prediction error when the spectral density is positive almost everywhere on a finite union of supporting arcs. The limit is the transfinite diameter of the support. The [published survey](https://doi.org/10.1214/23-PS21) also discusses capacity calculations for arcs.

The general use of conditional entropy to bound nonlinear prediction error is also classical. See, for instance, [Fang et al., Theorem 2](https://arxiv.org/abs/1904.04765). The specific step here is to control the entropies themselves, uniformly on compact sets of sampling steps.

Here the Haar autocorrelation has a purely atomic spectral measure. Indeed the phase characters are orthogonal, so the measure consists of point masses of weight equal to the squared Fourier coefficient modulus at the sampled frequencies $e^{ih(p+\varphi q)}$, adding masses at coincidences. Their support is the closure of the sampled band by Section 25.3 and almost sure nonvanishing of the labels. The Chebyshev argument explains the geometric rate in the linear upper bound. The density and conditional entropy estimates supply the lower bound against all measurable predictors for this particular signal. No general assertion for arbitrary atomic spectra or claim of priority is intended.

The observations here are exact, equally spaced and scalar. The probability law averages over initial angles. At a resonant sampling step one discrete orbit need not sample Haar measure on the full torus. The result gives no noise stability estimate for the optimal predictor. [Section 21](21-delays.md#cor-delay-prediction) gives an explicit noise calculation for a different linear rule.

---

[← Packing criterion](24-criterion.md) · [Article contents](README.md)
