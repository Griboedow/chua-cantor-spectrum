# 15. Equal spectra, different interiors

[Article contents](README.md) · Section 15 of 25

Two signals can agree in every entry of the lagged covariance matrix, at every lag and every irrational clock ratio, yet give a surface in one experiment and a set containing a ball in the other. The example runs inside the central branch of [the original system](01-system.md). The loss of information occurs before any nonlinear switching.

We first give one pair with a short formula. The later constructions keep **even the third-order correlations** fixed while encoding an arbitrary subset of a countable family of ratios. [Theorem 15.5](15-twins.md#thm-dense-code) allows any prescribed dense countable family. The difference concerns the actual three state coordinates. No delay embedding or change of observable is needed.

<a id="thm-twin"></a>

### Theorem 15.1 · A pair differing by a phase shift in selected Fourier columns

Fix $\lambda_*=\sqrt2$. There are two real scalar $C^{0,1/2}$ drives $f_A,f_B$ with identical Fourier magnitudes on $\mathbb T^2$. For every irrational $\lambda$ their steady signals $(f,x,y,z)$ have the same means and the same full matrix of second moments at **all** time lags. The table describes the closures in $(x,y,z)$ alone. Each dimension entry holds for Hausdorff, packing and both box dimensions.

| Ratio | Drive A | Drive B |
|---|---|---|
| $\lambda_*$ | Dimension 2, zero volume | Contains an open set, dimension 3 |
| Every other irrational | $C^1$ image, dimension 2 | $C^1$ image, dimension 2 |

At $\lambda_*$ the steady time law for B dominates a positive constant times volume on an open set. The third-order lag correlations of $x$ distinguish the drives at **any one** irrational ratio.

## 15.1 · Two transverse coordinates

Write $(a,b)$ for the angles, taking $-\pi<a<\pi$ in the charts below. Use the Hilbert path $H$ from $(0,0)$ to $(1,0)$ in the unit square. For precision, on the four successive quarters compress the parameter and apply the following four contractions to $H$ in order.

$$
(x,y)\longmapsto
\tfrac12(y,x),\quad
\tfrac12(x,y+1),\quad
\tfrac12(x+1,y+1),\quad
\tfrac12(2-y,1-x).
$$

These rules preserve the prescribed endpoints and give matching values at the joins. Iteration contracts in the supremum norm. The $4^n$ equal time intervals map into all dyadic squares of side $2^{-n}$, one each. Two sufficiently close times lie in the same or adjacent intervals at the scale just above their distance, proving $1/2$-Hölder continuity. Integrating a continuous test function gives the same limit as equal-weight sums on those squares. Thus uniform time maps to uniform area and the image is the entire square.

For $w=\pi/8$, let $(G_1,G_2)(r)=H(1-|2r/w-1|)$ on $[0,w]$ and zero elsewhere on the circle. This goes forward and backward, with both ends at zero. Put

$$
u(r)=\sum_{l=0}^3(-1)^l G_1(r-l\pi/2),\qquad
v(r)=G_2(r)-G_2(r-\pi).
$$

Choose $d_A=\pi/4$ and $d_B=0$. The pair $(u(r),v(r-d_A))$ ranges along the two coordinate axes, a union of two segments. The pair $(u(r),v(r-d_B))$ visits the entire unit square on $[0,w]$. For both pairs the first coordinate uses only frequencies $2\bmod 4$ and the second only odd frequencies. In particular both coordinates have mean zero.

## 15.2 · The input and the exact trajectory closure

Use the cutoff $\chi$ of [Section 2.3](02-cantor.md#eq-profile), supported on $[-1,2]$ and equal to one on $[0,1]$. Put $\psi(a)=\chi(4(a+2))$, supported on $[-2.25,-1.5]$, and $\eta=10^{-12}$. For either shift $d$ take

<a id="eq-twin"></a>

$$
\begin{aligned}
r&=3(b-\lambda_*a)\pmod{2\pi},\\
X_d&=\eta\big(\sin a+\chi(a)[u(r)+a v(r-d)]+\psi(a)\cos b\big),\\
f_d&=D(D_{\lambda_*})X_d/1.4.
\end{aligned}
\tag{15.1}
$$

The shear $r$ need only be defined in the chart. The cutoff kills its contribution near the seam. The operator uses the cubic $D$ of [Section 1](01-system.md) and differentiates at fixed $r$ in the rough term. Thus $f_d$ is $1/2$-Hölder. To check the scale, the cutoff and its first three derivatives are bounded by $M=9^3 3^9$ by expansion of the polynomial in Section 2.3. On its support the linear factor multiplying $\chi$ has size at most 3 and derivative at most 1 along the flow. On the disjoint smooth patch the $k$-th directional derivative for $k\le3$ is bounded by $M(4+\sqrt2)^k$. Hence

$$
\|f_d\|_\infty\le
\eta\,(21.136/1.4)\big(1+M(4+\sqrt2)^3\big)<0.04.
$$

This suffices by the central-branch criterion $\|f\|_\infty<0.8$ in [Section 6](06-audit.md). All subsequent comparisons use the same drive while $\lambda$ varies.

At $\lambda_*$ the exact steady state is recovered from the jet $(X,X',X'')$ of $X=X_d$ along $D_{\lambda_*}$ by the invertible linear transformation

$$
x=X,\qquad y=(X'+1.12X)/1.4,\qquad
z=(X''+1.12X')/1.4-X+y .
$$

Indeed substitution gives the three equations and boundedness gives uniqueness. The determinant of the transformation is $1/1.4^2$. In particular the entire past is already accounted for. On $0\le a\le1$, with $U=u(r)$ and $V=v(r-d)$, the normalized jet is

<a id="eq-twin-jet"></a>

$$
(X,X',X'')/\eta=(\sin a+U+aV,\ \cos a+V,\ -\sin a).
\tag{15.2}
$$

Recover $a$ from the third entry, $V$ from the second and $U$ from the first. The absolute Jacobian from $(a,U,V)$ to the physical state is $\eta^3\cos(a)/1.4^2$.

For A the entire rough chart is covered by two Lipschitz images of rectangles, using $a$ and one of the two independent axis parameters. The rest is smooth. Equation [(15.2)](15-twins.md#eq-twin-jet) on either nontrivial axis supplies a two-dimensional patch. For B the image of $(0,1)^3$ in the variables $(a,U,V)$ is open. On the core the transverse angle is uniform for each fixed $a$, since multiplication by three preserves uniform measure on the circle. The part with $0\le r\le w$ therefore contributes the density

$$
\frac{1.4^2 w}{(2\pi)^2\eta^3\cos a}
$$

on that open set. Its volume is $\eta^3\sin(1)/1.4^2$ and the specified part of the law has mass $1/(32\pi)$. This statement concerns a part of the time law. A region where both cutoffs vanish already contributes mass on a curve.

## 15.3 · Off the target and equality of statistics

For $\lambda\ne\lambda_*$ the rough input $g$ in channel three has continuous $D_{\lambda_*}g$. With $\mathcal R_\lambda$ the response operator on vector inputs, integration by parts gives

$$
\partial_b\mathcal R_\lambda g
=\frac{g+B\mathcal R_\lambda g-\mathcal R_\lambda D_{\lambda_*}g}
{\lambda-\lambda_*}.
\tag{15.3}
$$

This follows first for smooth functions and then by smoothing the transverse paths uniformly. The derivative along the flow is continuous too, so both steady maps are $C^1$.

Here is a rank test we will reuse. The only vertical Fourier indices $q$ are zero, multiples of three, and $\pm Q$ from the smooth patch, with $Q=1$ here and $3\nmid Q$ in general. The zero column of $x$ is $x_0(a)=\eta\sin a$. Let $h(a)$ denote its column $Q$, which is nonzero as a function because the corresponding forcing is nonzero and the transfer multiplier $1.4/D(i\xi)$ never vanishes. The $Q$ column of $x_a y_b-x_b y_a$ equals

$$
\frac{iQ}{1.4}\left[x_0'(h'+i\lambda Q h)-x_0''h\right].
$$

Only columns zero and $Q$ can contribute. Products of the $L^2$ derivatives have absolutely convergent convolution at each fixed index by Cauchy–Schwarz. If this minor vanished identically, then $h=C\cos(a)e^{-i\lambda Q a}$ between successive zeros of $\cos a$. The constants match by differentiability at the simple zeros. Periodicity is impossible for a nonzero such column at irrational $\lambda$. Thus the rank is two somewhere. The bounds on all stated dimensions follow from a local patch and the global $C^1$ parametrization.

For the statistical claim, write $k=(p,q)$, $\xi_k=p+\lambda q$, and

$$
W_k=\begin{pmatrix}1\\(i\xi_k I-B)^{-1}e_3\end{pmatrix}.
$$

Passing from B to A multiplies every column $q=3m$ with odd $m$ by $e^{-imd_A}$ and leaves all others unchanged. This holds for the drive itself, because a Fourier multiplier commutes with the phase change. The lagged second moment matrix for the column vector $F=(f,x,y,z)^{\mathsf T}$ is

$$
\lim_{T\to\infty}\frac1T\int_0^T F(t+\tau)F(t)^{\mathsf T}\,dt
=\sum_{k\in\mathbb Z^2} e^{i\xi_k\tau}|\widehat f(k)|^2 W_k W_k^* .
\tag{15.4}
$$

Unique ergodicity and Parseval give the identity. The series converges absolutely by square summability and bounded transfer. The means agree as well. This establishes every second-order assertion simultaneously for every irrational $\lambda$.

## 15.4 · Detecting the missing phase

<a id="eq-poly"></a>

For a continuous scalar phase function $x$, the lag correlation of order $m$ is the Haar mean of $x(\theta)\prod_{l=1}^{m-1}x(\theta+t_l)$, with independent phase lags $t_l\in\mathbb T^2$. Its Fourier coefficient in these lags is

$$
\widehat x(k_1)\cdots\widehat x(k_{m-1})
\widehat x(-k_1-\cdots-k_{m-1}).
\tag{15.5}
$$

Fubini gives the formula directly. Independent real time lags trace a dense set in the product of lag tori for each irrational $\lambda$, so exact time correlations determine these coefficients by continuity.

For $m=3$ take vertical indices $3,3,-6$. In the target $X_d$, the integral over $a$ of the product of these three columns is a nonzero constant times

$$
e^{-2id}\int_{-\pi}^{\pi}\chi(a)^3 a^2\,da .
$$

The shear phases cancel. The path coefficients are nonzero since $G_1,G_2$ are nonnegative with positive integrals and $\cos(2r),\cos r>0$ on $[0,w]$. The smooth horizontal columns have absolutely summable Fourier series, hence at least one triple of horizontal frequencies summing to zero contributes a nonzero product. Moving from $X_d$ to the drive and then to $x$ at any other ratio multiplies each factor by a nonzero number independent of $d$. Thus the product in [(15.5)](15-twins.md#eq-poly) changes by $e^{-2id_A}=-i$. This proves Theorem [15.1](15-twins.md#thm-twin).

## 15.5 · A full set of binary choices hidden from third-order data

<a id="thm-code"></a>

### Theorem 15.2 · Prescribed interior at countably many ratios

Write $\lambda_j=\sqrt2+j$ for $j=0,1,2,\ldots$. There is a family of scalar $C^{0,1/2}$ drives indexed by **all** subsets $J\subseteq\{0,1,2,\ldots\}$. All drives have the same Fourier magnitudes. At each irrational test ratio the joint steady signals $(f,x,y,z)$ have the same lagged moments of orders one, two and three for all choices of components and time lags across this entire family.

For the drive indexed by $J$ the closure in $(x,y,z)$ has interior precisely at the ratios $\lambda_j$ with $j\in J$. There the time law has a nonzero absolutely continuous component. At every other irrational ratio all four dimensions in Theorem 15.1 equal two. Fourth-order lag correlations of $x$ at any one irrational test ratio determine $J$ within the family.

### Separating the Fourier columns

Use a fresh copy of the path in Section 15.1 with $w=\pi/20$. Set $t_l=2\pi l/10$ and

$$
u_*(r)=\sum_{l=0}^9\cos(t_l)G_1(r-t_l),\qquad
v_*(r)=\sum_{l=0}^9\cos(3t_l)G_2(r-t_l).
$$

For $d=\pi/10$ the supports of $u_*(r)$ and $v_*(r-d)$ are disjoint. For $d=0$ the two coordinates together fill the square on $[0,w]$. Summing roots of unity shows that the only allowed frequencies of $u_*$ are $\pm1\bmod 10$, and of $v_*$ are $\pm3\bmod 10$.

Let $q_j=3\cdot5^{j+3}$ and $r_j=q_j(b-\lambda_j a)$. The nonzero vertical indices in chart $j$ are $q=q_j m$ for these permitted residues $m$. In particular $q$ is odd, divisible by three, and divisible by exactly $j+3$ powers of five. Thus no two charts can affect the same column. Set $d_j=0$ for $j\in J$ and $d_j=\pi/10$ otherwise.

### Removing the memory of the other charts

Disjoint input supports alone would leave small tails in the responses. Such tails could destroy the exact parameter count in a rough chart. We arrange that each chart sends the state back to zero at **every** $\lambda_i$ before the next chart begins.

Let $\beta_1,\beta_2,\beta_3$ be the distinct real roots of $D$ identified in [Section 6](06-audit.md). For a positive integer $q$ let $K_q$ be the convolution on the real line of three probability densities proportional, respectively, to

$$
e^{\beta_l t}\mathbf1_{[-\pi/q,\pi/q]}(t),\qquad l=1,2,3.
$$

The result is supported in $[-3\pi/q,3\pi/q]$. For any nonzero integer $n$ it satisfies

$$
\int K_q(t)e^{-\beta_l t}e^{inqt}\,dt=0,\qquad l=1,2,3.
\tag{15.6}
$$

The transform of the convolution factors. The factor indexed by $l$ integrates a nonconstant integer harmonic over one period.

To see the consequence, consider an input supported in an interval of the first angle and given there by

$$
g(a,b)=D(D_{\lambda_j})\big[(K_{q_j}*P)(a)\,L(r_j)\big]/1.4
$$

for a compactly supported $C^4$ envelope $P$ and a continuous mean-zero periodic path component $L$. The convolution is in $a$ before multiplication by the path. On a passage through the interval at ratio $\lambda_i$, write $b=b_0+\lambda_i a$. Up to a constant factor the $m$-th harmonic of the drive becomes

$$
[K_{q_j}*D(\partial_a)P](a)\,e^{\mathrm i m q_j(\lambda_i-\lambda_j)a}/1.4 .
$$

For $i\ne j$ we have $\lambda_i-\lambda_j=i-j\in\mathbb Z\setminus\{0\}$. For $m\ne0$, equation (15.6) makes its integral against $e^{-\beta_l a}$ vanish for each $l$. Since $B$ has three distinct eigenvalues, the variation-of-constants integral with factor $e^{-Ba}e_3$ vanishes as well. This gives zero outgoing state from zero incoming state. Uniform approximation by mean-zero trigonometric polynomials gives the same conclusion for $L$. At $i=j$ the exact compactly supported jet already proves the assertion. Repeating the zero-entry solution at each visit gives a bounded entire response, hence the unique one. The argument works with any positive carrier $q$ in place of $q_j$ and any base slope $\lambda_j$ in the progression.

### The complete drive

Take $c_j=2^{-j}$, $h_j=2^{-j-4}$, $\chi_j(a)=\chi((a-c_j)/h_j)$, and define the two envelopes

$$
A_j=K_{q_j}*\chi_j,\qquad T_j=K_{q_j}*(a\chi_j).
$$

The last expression means convolution with the function $a\mapsto a\chi_j(a)$. Write $b_j=3\pi/q_j<h_j/2$. Both supports are contained in

$$
L_j=[c_j-h_j-b_j,c_j+2h_j+b_j].
$$

These intervals are pairwise disjoint and lie in $(0,\pi/2)$. On the nonempty interval $I_j=(c_j+b_j,c_j+h_j-b_j)$ we have $A_j=1$, $T_j=a-\mu_j$ with $\mu_j=\int t K_{q_j}(t)\,dt$.

For a separate smooth rank patch use $Q=16$ and $R=(K_Q*\psi)(a)\cos(Q(b-\lambda_*a))$. Its support lies in $(-\pi,0)$. Take

$$
\begin{aligned}
P_j(a,b)&=A_j(a)u_*(r_j)+T_j(a)v_*(r_j-d_j),\\
f_J&=\frac{\varepsilon}{1.4}\left[
D(\partial_a)\sin a+D(D_{\lambda_*})R+
\sum_{j\ge0}2^{-10(j+1)}D(D_{\lambda_j})P_j\right],
\qquad \varepsilon=10^{-16}.
\end{aligned}
\tag{15.7}
$$

Each chart term is extended by zero before addition. The smooth rank patch also has zero outgoing state at every target by the preceding argument with base slope $\lambda_*$. In (15.7) derivatives act only on the indicated factors.

For explicit bounds the $k$-th envelope derivatives through order four are bounded by $6\cdot 9^4 3^9 h_j^{-k}$ for each of $A_j,T_j$, by the product rule and averaging. For the smooth patch $D_{\lambda_*}$ differentiates its envelope only. Consequently

$$
\|f_J\|_\infty\le\frac{21.136\varepsilon}{1.4}
\left[1+4^3 M+
12\cdot9^4 3^9\sum_{j\ge0}2^{-10(j+1)} h_j^{-3}\right]<0.001.
$$

The $1/2$-Hölder norms of the unweighted drive terms are bounded by a constant times $h_j^{-4}+h_j^{-3}\sqrt{q_j(1+|\lambda_j|)}$, from the path modulus and the shear. The weights make this summable. The same weights make the suprema of the directional derivatives along each term's own slope summable by the $h_j^{-4}$ bound.

### Checking every ratio

At $\lambda_i$ all responses other than the sine baseline and chart $i$ vanish throughout $L_i$. In the interior core $I_i$ the jet after division by $\varepsilon$ becomes

$$
\big(\sin a+\rho_i[U+(a-\mu_i)V],\ \cos a+\rho_i V,\ -\sin a\big),
\quad
\rho_i=2^{-10(i+1)},\quad
(U,V)=(u_*(r_i),v_*(r_i-d_i)).
$$

Its absolute Jacobian in $(a,U,V)$ is $\rho_i^2\cos a>0$. If $i\in J$, the unit square and uniform area property give the open set and the stated time law as in Section 15.2. If $i\notin J$, two Lipschitz sheets cover the image on $L_i$ and a two-dimensional patch is present.

For the last upper bound one must also control the infinitely many other charts together. Off the progression the distance from a fixed $\lambda$ to all $\lambda_j$ is positive. At $\lambda=\lambda_i$ the distance to every other slope is at least one. Formula (15.3) and the summability just proved give uniform convergence of the series of $b$ derivatives after removing any resonant chart. The derivatives along $D_\lambda$ sum uniformly by the response equation. The resulting remainder is a single $C^1$ map of the torus. This bounds the image dimension outside $L_i$ by two in the separated case. Off the progression the rank test of Section 15.3 applies to the whole map with $Q=16$. Rational trajectories are periodic by [Section 1](01-system.md) and have empty interior.

### Checking every lag

The only effect of the choice in chart $j$ is multiplication of its $v_*$ columns $q=q_j m$ by $e^{-imd_j}$. Each component of the response inherits this phase. This proves equality of magnitudes and all second moments. For third moments consider any triple of modes summing to zero. Three rough vertical indices are impossible by parity. A triple involving both rough indices and the smooth rank patch is impossible unless the smooth indices sum to zero modulo three, which with at most two of $\pm16$ requires an opposite pair. The remaining index would then be zero. Thus any triple involving a rough column has opposite rough indices and a zero column. Their factors cancel, proving the third-order assertion by the mixed-component version of (15.5).

For fourth moments take vertical indices $q_j,q_j,q_j,-3q_j$. In the chart profile $P_j$ the integral of the product of those columns is a nonzero constant times

$$
e^{3\mathrm i d_j}\int A_j(a)^3 T_j(a)\,da .
$$

The path coefficients at harmonics 1 and 3 are nonzero by positivity, the small support and the indicated cosine weights. The envelopes are nonnegative and strictly positive together on $I_j$. As in Section 15.4, some horizontal frequencies summing to zero give a nonzero product, and transfer through (15.7) and the response at the test ratio preserves this property. Its two possible phases are distinct and independent of all other choices. This reads each bit from the exact fourth-order lag function. This is an identifiability statement with infinite precision. The small weights preclude a uniform noise margin for this test.

## 15.6 · Choosing the ratios in advance

<a id="cor-code"></a>

### Corollary 15.3 · Finite lists and separated infinite lists

Theorem 15.2 also holds for any prescribed finite list of distinct irrational ratios, and for a countably infinite list of distinct irrational ratios satisfying

$$
\sum_{i\ne j}|\lambda_i-\lambda_j|^{-1}<\infty
\qquad\text{for each }j.
$$

Here is the modification. Take $q_j=3\cdot5^{k_j}$ with strictly increasing integers $k_j$. For chart $j$ convolve the three exponential windows separately for **each** $i\ne j$, replacing the half-width $\pi/q_j$ by $\pi/(q_j|\lambda_i-\lambda_j|)$. Use the resulting convolution in both envelopes. In the infinite case the sum of independent variables with these window laws converges absolutely because the support radii are summable. Its law gives the required convolution. An empty convolution means a unit point mass at zero.

Choose $k_j$ large enough that the sum of all the radii for this chart is less than $h_j/2$. This sum replaces $b_j$ in the support and core formulas. Each transform zero needed for target $i$ follows from the factor assigned to $i$, by conditioning on the sum of all the other variables. Use the same rule with base slope $\lambda_0$ and carrier $Q$ a sufficiently large power of two for the smooth rank patch, with total radius less than $1/2$. The progression proof used the arithmetic spacing only for those zeros and the off-target distance bound. The displayed summability condition implies there are only finitely many targets in any bounded interval.

For arbitrarily fast growing carriers, replace $2^{-10(j+1)}$ in (15.7) and the corresponding core formula by

$$
\frac{2^{-10(j+1)}}{1+\sqrt{q_j(1+|\lambda_j|)}} .
$$

This preserves convergence, confinement, the nonzero Jacobian and the phase tests. The powers of five still separate the columns and $3\nmid Q$. All conclusions follow.

<a id="cor-bounded"></a>

### Corollary 15.4 · Infinitely many choices in a bounded interval

The conclusions of Theorem 15.2 also hold for

$$
\lambda_j=1+\frac{1}{\sqrt2+j^2},\qquad j=0,1,2,\ldots .
$$

These ratios accumulate at the rational slope 1. The proof needs to account for the changing speed of the first clock in a new basis. Use torus coordinates $a=\theta_2-\theta_1$, $b=\theta_1$, an integral change of determinant $-1$. At an irrational ratio write

$$
D_\lambda=v E_\nu,\qquad v=\lambda-1,\qquad
\nu=1/v,\qquad E_\nu=\partial_a+\nu\partial_b.
$$

Now $\nu_j=\sqrt2+j^2$ satisfies the summability in Corollary 15.3 and $0<v_j=1/\nu_j<1$. Use that construction for the $\nu_j$ in the shears, carrier choices, weights and window widths. In the window assigned to the passage at $\nu_i$, replace $e^{\beta_l t}$ by $e^{\beta_l t/v_i}$. Indeed the propagator in the $a$ coordinate at that passage is generated by $B/v_i$, and the frequency in the cancellation integral is $m q_j(\nu_i-\nu_j)$. The extra factor $1/v_i$ multiplying the forcing in this integral leaves every zero unchanged. The support and averaging estimates hold for all the new probability windows.

Keep $D(\partial_a)\sin a$ as the baseline term in (15.7). Use $D(v_j E_{\nu_j})$ on the $j$-th profile and $D(v_0 E_{\nu_0})$ on the smooth rank patch. The bounds on each envelope contribution through order four still apply since $v_j<1$. At an irrational test ratio the baseline response in $x$, divided by $\varepsilon$, is

$$
s_v(a)=\operatorname{Im}\left[\frac{D(\mathrm i)}{D(\mathrm i v)}e^{\mathrm i a}\right].
$$

It is a nonzero sinusoid. On the core at $\lambda_i$ the normalized jet is now

$$
\big(s_{v_i}+\rho_i[U+(a-\mu_i)V],\
v_i(s_{v_i}'+\rho_i V),\ -v_i^2s_{v_i}\big),
$$

where $\rho_i$ is the modified weight. Its Jacobian has absolute value $\rho_i^2 v_i^3|s_{v_i}'|$, positive on some open subinterval of $I_i$. This suffices for both the open set and the separated sheet assertions.

For each fixed irrational test ratio, smoothing of nonresonant chart terms follows from (15.3) with numerator

$$
g+B\mathcal R_\lambda g-v\mathcal R_\lambda E_{\nu_j}g
$$

and denominator $v(\nu-\nu_j)$. The $E_{\nu_j}$ derivatives differentiate the envelopes only, so the summability argument is unchanged. The vanishing rank minor would now require $h=C s_v' e^{-\mathrm i Q\nu a}$, again incompatible with periodicity because $\nu$ is irrational. All vertical Fourier support tests survive, and the changed transfer factors still have no zeros. At the limit ratio 1 the trajectory is periodic. This proves the claimed bounded-interval example.

## 15.7 · Arbitrary countable sets, including dense ones

The zero-exit method in Theorem 15.2 keeps the smaller dimension exactly two. Allowing that dimension to rise to $5/2$ gives much greater freedom in choosing the ratios.

<a id="thm-dense-code"></a>

### Theorem 15.5 · Prescribed interiors with identical moments through order three

Take **any** countably infinite list of distinct irrational ratios $\Lambda=\{\lambda_j:j\ge1\}$. A single family of arbitrarily small scalar $C^{0,1/2}$ drives, one for each $J\subseteq\mathbb N$, has the following properties.

* The full lagged moments of $(f,x,y,z)$ through order three agree at every irrational test ratio. The fourth-order lag function of $x$ at any one such ratio identifies $J$ within this family.
* At $\lambda_j$ with $j\in J$, the closure contains an open set and the time law has a nonzero absolutely continuous component.
* At $\lambda_j$ with $j\notin J$, Hausdorff, packing and both box dimensions equal $5/2$.
* At every other irrational ratio, Hausdorff and lower box dimensions equal two. Outside $\overline\Lambda$ the map is also $C^1$.

Thus even on a prescribed dense countable set, at each ratio independently, one can hide the difference between a fractal of dimension $5/2$ and a solid from all second- and third-order correlations.

### The profiles

Use the enlarged-square curve $K$ and active intervals from [the filling lemma in Section 13.2](13-volume.md#thm-volume-countable). On the middle half of $[0,w]$, $w=\pi/20$, use an increasing affine rescaling of its parameter to trace $K+C(1,1)$ for a constant $C>1+\|K\|_\infty$. Join to zero by straight segments on the outer quarters and set the path equal to zero elsewhere. Call its coordinates $G_1,G_2$. They are nonnegative, $1/2$-Hölder, and on every sufficiently deep rescaled active interval their joint image contains a square. The filling lemma still applies there since the translation is absorbed into the additive term.

Make $u_*,v_*$ from these paths exactly as in Section 15.5. Use $q_j=3\cdot5^{j+3}$, $r_j=q_j(b-\lambda_j a)$ and the same shift choices $d_j$. This time use overlapping first-angle supports and no window convolution. Before one common final rescaling the input is

$$
\begin{aligned}
f_J&=f_0+\sum_{j\ge1}w_j g_{j,d_j},\qquad f_0=\cos a+\cos b,\\
P_{j,d}&=\chi(a)[u_*(r_j)+a v_*(r_j-d)],\qquad
g_{j,d}=D(D_{\lambda_j})P_{j,d}/1.4.
\end{aligned}
\tag{15.8}
$$

The weights will be positive and the same for every $J$. The support and phase proofs of Section 15.5 apply unchanged with $Q=1$. The fourth-order test uses the nonzero factor $\int a\chi(a)^4\,da=\tfrac12\int\chi(a)^4\,da$ by symmetry about $1/2$. The path coefficients at harmonics 1 and 3 are nonzero by positivity and the support length.

### Choosing the weights simultaneously

Use the physical jet coordinates $(x,D_\lambda x,D_\lambda^2x)$ from Section 15.2. At $\lambda_j$, let $(R_0,R_1,R_2)$ denote the response in these coordinates with chart $j$ omitted. Work locally in $(a,r)=(a,r_j)$ using $b=\lambda_j a+r/q_j$. On $0<a<1$, the full jet is

$$
(R_0+w_j[U+aV],\ R_1+w_jV,\ R_2),
\quad (U,V)=(u_*(r),v_*(r-d_j)).
$$

For each $j$ choose a test point $p_j=(a_j,r_{*,j})$ here with $r_{*,j}$ in the rescaled intersection of the active sets, so that for the baseline alone

$$
\partial_a R_2(p_j)\ne0,\qquad
\det\frac{\partial(R_1,R_2)}{\partial(a,r)}(p_j)\ne0.
\tag{15.9}
$$

Indeed the baseline $x$ is a sum of two nonzero sinusoids in $a,b$ separately, by the nonvanishing transfer. Its third flow derivative is nontrivial. The indicated determinant is also a nontrivial trigonometric polynomial, since the two modes of $(D_\lambda x,D_\lambda^2x)$ at $(1,0),(0,1)$ have linearly independent complex columns for irrational $\lambda$. Their multipliers are proportional to $(1,\mathrm i)$ and $(1,\mathrm i\lambda)$ with nonzero factors. The coordinate shear has nonzero determinant. The product of both tests is analytic and nontrivial, so it cannot vanish for every $a$ in an interval and every $r$ in a set with an accumulation point.

For either possible shift the response to $g_{j,d}$ at $\lambda\ne\lambda_j$ has $C^1$ norm bounded by $C_j(1+|\lambda|)(1+|\lambda-\lambda_j|^{-1})$ by (15.3). Put

$$
t_n=\min\left(2^{-n},\ \tfrac13\min_{1\le i<j\le n+1}|\lambda_i-\lambda_j|\right),
\qquad e_n=t_n^n .
$$

At stage $n$ choose $w_n>0$ small enough that

$$
w_n\left(1+C_n+\max_d\|g_{n,d}\|_{C^{0,1/2}}
+\sum_{i<n}C_n(1+|\lambda_i|)(1+|\lambda_i-\lambda_n|^{-1})\right)
\le 2^{-n}e_n.
$$

This ensures summable input norms and $C^1$ convergence of each omitted-chart remainder at its own test ratio. We additionally keep both tests (15.9) nonzero for **all** earlier and future choices, always omitting the test chart itself. At stage zero they are nonzero for every $j$. For $j>n$ and each finite pattern of shifts through stage $n$, each test is a polynomial in $w_n$ with nonzero constant term by induction. Avoid its finitely many roots, excluding only countably many numbers over all such conditions. For $j=n$ the omitted-chart tests do not change. For $j<n$ require the change of each test to be at most $2^{-n-1}$ times its preceding absolute value. These are finitely many smallness requirements by continuity. This induction is possible and the product $\prod_{n\ge1}(1-2^{-n-1})$ is positive. Both tests consequently survive the limit for every pattern.

### Two geometries at every target

For $j\in J$, use $(\zeta,r)=(R_2,r)$ near $p_j$ by the first test. At each fixed $\zeta$ the first two jet entries are a Lipschitz perturbation of the curve with invertible coefficient matrix

$$
w_j\begin{pmatrix}1&a(\zeta,r)\\0&1\end{pmatrix}.
$$

Apply the filling lemma in Section 13.2 uniformly on a small compact coordinate rectangle. A common deep interval of the curve yields filled parallelograms depending continuously on $\zeta$, hence an open subset in three dimensions. The null-image property proved there supplies the absolutely continuous component.

For $j\notin J$, on this same path segment $V=0$. The second test makes

$$
(a,r,u)\longmapsto(R_0(a,r)+w_j u,R_1(a,r),R_2(a,r))
$$

locally bi-Lipschitz near $(p_j,G_1(r_{*,j}))$. Restrict to a small $a$ interval and a deep active interval in $r$. The image therefore contains a bi-Lipschitz copy of the graph $(a,r,G_1(r))$ over this rectangle. Its Hausdorff dimension is at least $5/2$. Indeed, a ball of radius $h$ on the graph maps under $(a,r,G_1(r))\mapsto(a,G_1(r),G_2(r))$ into a box of sides $O(h),O(h),O(\sqrt h)$. The whole mapped image contains a product of an interval and a square. Any covering must therefore have $\sum h^{5/2}$ bounded below.

For the matching upper bound, throughout the chart at most one rough scalar is active by disjoint supports. The response is a $C^1$ remainder plus a smooth vector coefficient times that scalar. On each of finitely many pieces the graph over $(a,r)$ of this $1/2$-Hölder function of $r$ requires $O(h^{-5/2})$ balls. Partition into $O(h^{-2})$ parameter squares and bound the height variation by $O(\sqrt h)$ in each. The state is a Lipschitz image of the graph. Away from the chart the remainder alone suffices.

### Controlling all other ratios

Fix an irrational $\lambda\notin\Lambda$. For infinitely many $n$, the distance to the first $n$ ratios is at least $t_n$. Otherwise for every sufficiently large $n$ some $j(n)\le n$ satisfies $|\lambda-\lambda_{j(n)}|<t_n$. Consecutive choices must be equal by the definition of $t_n$, forcing $\lambda$ to be a listed ratio. At each of the good indices the response through stage $n$ has $C^1$ norm $O_\lambda(1/t_n)$ by the weight bound. Its tail is $O(e_n)$ uniformly. Thus at radius $C e_n$ the full image needs at most $C_\lambda(e_n t_n)^{-2}$ balls. Since $\log(1/t_n)/\log(1/e_n)=1/n$, the lower box dimension is at most two. The response is $C^1$ outside $\overline\Lambda$ directly by (15.3).

For the lower bound use a strip around $a=-2$ where the input is just $f_0$. There $(f_0,D_\lambda f_0)$ has rank two near $b=\pi/2$, since its Jacobian there is $-\cos a$. In this open patch $D_\lambda x$ cannot vanish identically, since the equations would force $x,y,z,f$ constant along each short flow line and $D_\lambda f=0$. Near a point with $D_\lambda x\ne0$, use $x$ and a transverse parameter as continuous coordinates by strict flow monotonicity. If $y$ varies on a fixed $x$ slice, the planar image contains a rectangle by continuity and the intermediate value theorem. Otherwise $y$ is a smooth function of $x$ locally, by following one flow line where the input is smooth. Then $D_\lambda x$, $z=D_\lambda y-x+y$, $f$ and $D_\lambda f$ are all smooth functions of $x$ by the equations. This contradicts the open image of $(f,D_\lambda f)$. The rectangle gives the required lower bound. One common rescaling of all inputs completes the proof.

The qualification about **lower** box dimension matters. When the selected set is dense, upper box dimension three holds on a residual set of ratios. For each $s<3$ and each $n$, the existence at some $0<h<1/n$ of more than $h^{-s}$ points in the phase image with pairwise distances strictly greater than $2h$ is open in the ratio by continuity of the response, and holds on every selected ratio. Intersect these open dense sets over $n$ and a sequence $s\uparrow3$, then discard the countable listed and rational ratios. At all remaining ratios in this residual set the Hausdorff dimension is two while the upper box dimension is three.

## 15.8 · Scope and precedents

The Hilbert construction is classical. Phase randomization preserving auto- and cross-correlations is a standard method in [multivariate surrogate data](https://doi.org/10.1103/PhysRevLett.73.951) (Prichard and Theiler, 1994). The use of triple correlations to detect phase information goes back at least to [Bartelt, Lohmann and Wirnitzer](https://doi.org/10.1364/AO.23.003121) (1984). General reconstruction from bispectra requires hypotheses on the Fourier support, as discussed by [Kakarala](https://arxiv.org/abs/0902.0196). Here the gaps in that support deliberately prevent recovery at order three in Theorem 15.2.

The claims specific to these constructions are the exact interior and dimension alternatives in one fixed three-state filter, the simultaneous comparison at every irrational test ratio, and independent choices on a prescribed countable set. Positive volume guarantees an absolutely continuous component in these examples. The statements do not require the entire time law to be absolutely continuous.

---

[← Solid responses](14-interior.md) · [Article contents](README.md) · [Two sinusoids →](16-two-tones.md)
