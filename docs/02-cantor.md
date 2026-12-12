# 2. An explicit Cantor set of maximal slopes

[Article contents](README.md) · Section 2 of 25

Here the clocks run at $(1,\lambda)$ throughout. We first specify a family of short straight segments in a torus chart. Their slopes read a sparse subsequence of the digits of a transverse coordinate. Prescribing two rough coordinates on the remaining digits gives the required dimension. Past visits to the chart can perturb the response, so we bound their increments, not just their amplitudes.

<a id="thm-explicit"></a>

### Theorem 2.1 · The explicit forcing

Let $\varphi=(1+\sqrt5)/2$, $M_j=16(j+1)!$, and define

$$
C=\left\{\varphi+\sum_{j\ge1}d_j 2^{-M_j}\ :\
d_j\in\{0,1\}\right\}.
$$

There is an explicitly specified scalar $f\in C^{2/3}(\mathbb T^2)$ acting in the third channel alone such that for every irrational $\lambda$

$$
\dim_{\rm H} S_\lambda
=\underline{\dim}_{\rm B} S_\lambda
=\overline{\dim}_{\rm B} S_\lambda
=\begin{cases}5/2&\lambda\in C,\\2&\lambda\notin C.\end{cases}
$$

The set $C$ is compact, perfect, totally disconnected, contains only irrationals and has upper box dimension zero. The same exceptional set for dimension greater than two holds if rational frequency ratios are allowed and one takes the closure of a single stationary trajectory.

## 2.1 · Address space and fibers

The tail after each digit is smaller than half its weight, so the coding of $C$ is a homeomorphism from the binary sequence space. At resolution between $2^{-M_{j+1}}$ and $2^{-M_j}$, at most $2^{j+1}$ balls suffice. If $\lambda=p/q$ belonged to $C$, truncation after digit $j$ would approximate $\varphi$ by a rational with denominator at most $q2^{M_j}$ and error at most $2^{1-M_{j+1}}$. This contradicts $|m\varphi-n|\ge 1/(3m)$ for positive integers $m$ and integers $n$. The latter follows by multiplying by the algebraic conjugate and using the integer norm, or by treating $|m\varphi-n|\ge1/2$ separately.

In $[0,1]$ construct a fat Cantor set $E$ by removing at step $n\ge1$ the middle open interval of length $4^{-n}$ from each surviving interval. The new lengths are $L_n=2^{-n-1}+2^{-2n-1}$. On $E$ let $b_n(r)$ indicate a right turn at step $n$ and set

$$
\psi(r)=\varphi+\sum_{j\ge1} b_{j^2}(r)2^{-M_j}.
$$

Across each gap $(a,b)$ interpolate the two endpoint values with the weight $3u^2-2u^3$, $u=(r-a)/(b-a)$, and extend constantly outside $[0,1]$. This is $C^1$ with $\psi'=0$ on $E$ and $\|\psi'\|_\infty<10^{-6}$. Indeed, if the first differing address digit is $n$, the change in $\psi$ is at most $2^{1-M_{\lceil\sqrt n\rceil}}$ and the distance is at least $4^{-n}$. The cubic interpolation multiplies this ratio by at most $3/2$. These ratios tend to zero. At an endpoint of a fixed gap the interpolant has zero derivative, and comparisons across gaps split at their endpoints. Also $0\le\psi-\varphi<2^{-31}$.

For every $\lambda\in C$ the fiber $E_\lambda=\psi^{-1}(\lambda)\cap E$ has Hausdorff dimension one. In fact, a probability measure obtained by choosing all free digits fairly assigns a nonempty level-$n$ cylinder mass $2^{-n+\lfloor\sqrt n\rfloor}$. An interval of length $2^{-n}$ meets at most four level-$n$ cylinders, by the lower bound on $L_n$. This gives a Frostman estimate for every exponent below one.

## 2.2 · A transverse curve with quantitative separation

Write $\alpha=2/3$, $a=2^{-\alpha}$ and $c=1/2+i\sqrt{a^2-1/4}$. Define the continuous complex path $K^*$ from $0$ to $1$ by

$$
K^*(u/2)=c\,\overline{K^*(u)},\qquad
K^*((1+u)/2)=c+(1-c)\overline{K^*(u)}.
$$

The two rules agree at the middle point and contract the path space in the uniform norm. The triangle with vertices $0,c,1$ contains the two image triangles, with vertices $0,c,a^2$ and $c,1,1-a^2$. They meet only at $c$, since $a^2<1/2$. Thus

<a id="eq-snow"></a>

$$
10^{-2}|u-v|^\alpha\le |K^*(u)-K^*(v)|\le 4|u-v|^\alpha.
\tag{2.1}
$$

For the upper bound use two consecutive dyadic intervals just longer than $|u-v|$. For the lower bound, a point in the right triangle is at distance at least $1/2$ from zero. Iteration of the left rule yields $|K^*(u)|\ge u^\alpha/2$ and reflection gives the other endpoint bound. Remove a common dyadic prefix. From $c$ the two cones have angular separation at least $2\arctan((1/2-a^2)/\operatorname{Im}c)$. The distance between points in the two cones is at least the sine of half this angle times the sum of their distances from $c$. Applying the endpoint bounds in the two children proves [(2.1)](02-cantor.md#eq-snow), also at dyadic endpoints by continuity.

Keep $K^*$ on $E$, interpolate linearly over every gap and extend constantly elsewhere. The resulting $K=K_1+iK_2$ has $|K|\le1$ and $[K]_\alpha\le12$ by splitting an increment into at most two partial gap increments and one increment with endpoints in $E$. Separation in [(2.1)](02-cantor.md#eq-snow) still holds for pairs in $E$.

## 2.3 · The profile

Put $\sigma=10^{-6}$ and $\eta=10^{-18}$. Define a chart on $(-2,3)^2$ by

$$
P(s,r)=\sigma(s,r+s\psi(r))\pmod{2\pi}.
$$

The inverse is Lipschitz with constant at most $10/\sigma$, since $1+s\psi'(r)>0.99$ and the chart is too small to wrap onto itself. Let $H(t)$ be zero for $t\le0$, one for $t\ge1$, and on $[0,1]$ set

$$
H(t)=\sum_{k=5}^9 {9\choose k}t^k(1-t)^{9-k},\qquad
\chi(t)=H(t+1)H(2-t).
$$

Thus $\chi$ is $C^4$, supported on $[-1,2]$, and one on $[0,1]$. In this chart write $L=\sigma^{-1}\partial_s$ and prescribe

<a id="eq-profile"></a>

$$
\begin{aligned}
X&=\eta\sigma^3\chi(s)\chi(r)(s^3+sK_1(r)+K_2(r)),\\
Y&=(LX+1.12X)/1.4,\qquad Z=LY-X+Y,\\
g(P(s,r))&=LZ+2.2Y+4.8Z=D(L)X/1.4 .
\end{aligned}
\tag{2.2}
$$

Extend $g$ by zero. Our final scalar drive is

<a id="eq-drive"></a>

$$
f(\theta)=\sum_{\ell=0}^5(-1)^\ell
g\big(\theta-(0,\ell\pi/3)\big)
+\eta\sigma^5(\cos\theta_1+\cos\theta_2).
\tag{2.3}
$$

This small smooth term and the alternating copies will certify rank at nonexceptional irrational slopes. The six supports are disjoint.

Here and below the large numerical margins are for reproducibility. For the sum of copies $g_*$ in [(2.3)](02-cantor.md#eq-drive),

$$
\|g_*\|_\infty\le 10^{13}\eta,\qquad [g_*]_\alpha\le10^{24}\eta .
$$

Indeed the absolute coefficient sum of $H$ on $[0,1]$ is bounded by $3^9$, so its derivatives through order four are bounded by $9^4 3^9$. At most one cutoff factor varies on each transition of $\chi$. For the zeroth order bound apply the product rule through order three to $\chi(s)$ times a polynomial of degree three with derivatives bounded by 13 on $[-1,2]$. For the seminorm, the coefficients of $1,K_1,K_2$ in $g/\eta$ and their first $s$ derivatives are bounded by $10^{13}$. Use $|\chi'|\le 9$ from the binomial derivative, $[K]_\alpha\le12$, the inverse chart bound and zero extension across the collar. These bounds in particular imply $\|f\|_\infty<0.8$. Scaling the whole profile down preserves all dimensions.

## 2.4 · The exact response on a fiber, up to a small perturbation

Fix $\lambda\in C$, $s\in[0,1]$, $r\in E_\lambda$ and $T=10^4$. During the past $T$ time units, only the current visit to the original chart contributes to the integral for $g_*$. To see this, a visit at lookback time $t$ requires $|t-2\pi m|\le3\sigma$ for $0\le m\le1592$. A possible translated copy also requires $|2\pi m\lambda-l\pi/3|\le20\sigma$ for some integer $l$, by the bounds on the two chart coordinates. For $m\ge1$ this gives

$$
|6m\varphi-l|\le60\sigma/\pi+6m2^{-31}
< 1/(18m),
$$

a contradiction. When $m=0$ only the original copy is possible and the straight line is $P(s-t/\sigma,r)$ throughout its passage through the support. There the time derivative is exactly $L$. Variation of constants, with zero data at the entrance, now gives

$$
U_\lambda(P(s,r))=(X,Y,Z)(s,r)+R(s,r)+W(s,r).
$$

Here $R$ denotes the $g_*$ integral from $T$ to infinity, and $W$ is the whole response to the smooth term in [(2.3)](02-cantor.md#eq-drive).

Use $d=|s-s'|+|r-r'|^\alpha$ on this fiber rectangle. The vector $(X,Y,Z)$ separates pairs by at least $10^{-6}\eta\sigma^3 d$. Indeed, one recovers $(X,LX,L^2X)$ by a linear map of norm below 12. Scaling those entries by $(1,\sigma,\sigma^2)/(\eta\sigma^3)$ gives $(p,p_s,p_{ss})$ for $p=s^3+sK_1+K_2$. Recover $s=p_{ss}/6$, $K_1=p_s-3s^2$, $K_2=p-s^3-sK_1$. If $A$ is the maximum of the three jet differences in absolute value, then $|\Delta s|\le A/6$, $|\Delta K_1|\le2A$ and $|\Delta K_2|\le11A/3$ on the core. Thus [(2.1)](02-cantor.md#eq-snow) gives $d\le501A$, proving the conservative bound. The upper Lipschitz estimate in $d$ is immediate.

The exponential estimate [(1.2)](01-system.md#eq-decay) and the preceding seminorm bound give

$$
|\Delta_r R|\le 60e^{-T/40}10^{24}\eta\,\sigma^\alpha|\Delta r|^\alpha .
$$

Along $s$, differentiation of the tail by a time translation gives $\partial_sR=\sigma(BR+e^{BT}e_3g_*(P-T\omega_\lambda))$. Thus $|\partial_s R|\le10^{17}\eta e^{-T/40}$. Also $|\Delta W|\le10^3\eta\sigma^6 d$ by direct differentiation. Together these errors cost less than half the lower separation. This comparison is uniform across all fibers.

Consequently $S_\lambda$ contains a bi-Lipschitz copy of $[0,1]\times E_\lambda$ with metric $d$. The product of length measure and the fiber measures above gives the Hausdorff lower bound $1+\beta/\alpha$ for every $\beta<1$. The upper bound $1+1/\alpha$ follows from the flow rectangles in Section [1](01-system.md).

## 2.5 · Transverse smoothing and rank off the Cantor set

If $\lambda\notin C$, the compact set $E$ has a neighborhood on which $\lambda-\psi(r)$ is bounded away from zero. Split $g$ by a $C^1$ cutoff in $r$ supported there and equal to one near $E$. The remaining part is $C^1$, because $K$ is affine or constant off $E$. Denote the first part, as a vector in channel three, by $h$. In its chart put $V=\partial_1+\psi(r)\partial_2$, so $Vh$ is continuous. Choose a $C^1$ function $a$ equal to $(\lambda-\psi(r))^{-1}$ near the support of $h$, extended by a cutoff. For the response operator $\mathcal R_\lambda h=\int_0^\infty e^{Bt}h(\theta-t\omega_\lambda)\,dt$ we have

$$
\partial_2\mathcal R_\lambda h
=ah+\mathcal R_\lambda\big[(Ba-(D_\lambda a)I)h-aVh\big].
$$

Indeed $\partial_2 h=a(D_\lambda h-Vh)$ for smooth data, and integration by parts gives the formula. Approximating $K$ uniformly by smooth paths gives uniform convergence of $h$ and $Vh$, justifying the identity for the actual profile. The derivative along the flow is continuous as well, so $U_\lambda$ is $C^1$.

The alternating translates force the second Fourier indices of $g_*$ to be $3$ modulo $6$. In the coefficient at $(1,1)$ of $\partial_1 U_\lambda\times\partial_2 U_\lambda$ the only surviving term is a nonzero scalar times $v(1)\times v(\lambda)$. The convolution at this coefficient is justified by Cauchy–Schwarz for the two $L^2$ derivatives. The first entry of $v(\xi)$ is $1.4/D(i\xi)$ and the ratio of the second to the first is $(i\xi+1.12)/1.4$. Thus every irrational $\lambda\notin C$ gives rank two somewhere. This completes the proof of Theorem [2.1](02-cantor.md#thm-explicit).

---

[← System and observable](01-system.md) · [Article contents](README.md) · [Dimension bounds →](03-bound.md)
