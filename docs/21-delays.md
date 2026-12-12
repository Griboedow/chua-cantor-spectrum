# 21. Two clocks, full dimension at every finite delay length

[Article contents](README.md) · Section 21 of 25

A single voltmeter records a bounded analytic signal from the steady Chua circuit. The closure of a plot of two readings separated by a fixed nonzero delay contains a region of the plane. Three distinct delays give a region in space. One hundred give a region in **one hundred dimensions**. This continues at every finite length, for one deterministic signal with zero entropy and a bounded frequency band.

Almost every finite record leaves a set of possible initial phases of Hausdorff dimension two, even if the record includes precise derivatives and time averages. An infinite past of that same voltmeter recovers both phases. Even a short history gives an exponentially accurate extrapolation in exact arithmetic. The distinction between small error and exact determination is essential.

<a id="thm-delays"></a>

### Theorem 21.1 · Every finite set of distinct times

Put $\varphi=(1+\sqrt5)/2$. There exists one arbitrarily small continuous real input $f$ in the third channel of [the Chua system](01-system.md#eq-chua) with the following properties. Use its steady response in the central region. At the ratio $\lambda=\varphi$ write

$$
u(t)=U_\varphi(\theta+t\omega_\varphi)=(x(t),y(t),z(t)),\qquad
f_t=f(\theta+t\omega_\varphi).
$$

1. Each of $x,y,z,f_t$ has an absolutely convergent exponential series in time, with angular frequencies in $[-2,2]$, and extends to an entire function of complex time. The dynamics on the joint stationary graph have zero topological entropy. State perturbations at fixed phases decay locally exponentially.
2. For all integers $m\ge1$, $L\ge0$ and all distinct real times $t_1,\ldots,t_m$, the vector
   $$
   J_{\mathbf t,L}(\theta)=
   \big(x^{(k)}(t_j)\big)_{1\le j\le m,\ 0\le k\le L}
   \tag{21.1}
   $$
   under normalized Haar phase area has a smooth compactly supported density on $\mathbb R^{m(L+1)}$. The density is jointly smooth in the distinct times and the target vector. In particular the $m$ snapshots $(x(t_j),y(t_j),z(t_j),f_{t_j})$, containing all three states and the input, have a smooth density in $\mathbb R^{4m}$.
3. For each fixed time pattern, the same law is obtained by translating the pattern along **any** one steady trajectory and averaging in continuous time. Its support is the closure of the translated observations, contains an open ball and is the closure of its interior. All four dimensions of the support in the sense of [Section 1](01-system.md) equal the ambient dimension.
4. At every other irrational $\lambda$, every finite collection of **state** snapshots has a $C^1$ phase parametrization and an image of dimension exactly two. This includes the scalar $x$ alone at any $m\ge2$ distinct times. The assertion off the target excludes the raw input and time derivatives.

The probability in the statement describes unknown initial phase. The construction uses random coefficients to choose a single profile once. After this choice there are no random innovations.

## 21.1 · Band limitation and detuning

Write $Q_n=4\cdot 2^n$ for $n\ge4$. For each integer $\ell$ with $|\ell|\le n$ use

$$
q_{n\ell}=Q_n+4\ell,\qquad
P_{n\ell}=\{p\in\mathbb Z:1/4\le p+\varphi q_{n\ell}\le2\}.
$$

Each set $P_{n\ell}$ has one or two elements. The vertical index ranges for consecutive blocks are disjoint since $2^n>2n+1$ for $n\ge4$. Take independent complex Gaussians $Z_{n\ell p}$ with independent standard real and imaginary parts and form the unscaled drive

$$
\begin{aligned}
F(a,b)&=\cos a+\cos(2a)+\cos b\\
&\quad+\operatorname{Re}\sum_{n\ge4}e^{-\sqrt n}
\sum_{|\ell|\le n}\sum_{p\in P_{n\ell}}
Z_{n\ell p}\, e^{i(pa+q_{n\ell}b)} .
\end{aligned}
\tag{21.2}
$$

The expected sum of absolute coefficient magnitudes is finite by $\sum n e^{-\sqrt n}<\infty$. Almost surely the series converges absolutely and uniformly. We work first with the linear response to $F$ and rescale at the end.

For a mode $(p,q)$ at slope $\lambda$, put $\tau=p+\lambda q$. The state multiplier is $v(\tau)=(i\tau I-B)^{-1}e_3$ and its first component is

$$
H(\tau)=\frac{1.4}{D(i\tau)}
$$

by [the transfer formula](04-random.md#eq-rnd-v). The denominator never vanishes for real $\tau$. At $\varphi$ the time frequencies of every mode obey $|\tau|\le2$. Thus the input and state series converge absolutely at complex time $t$ with bounds $C e^{2|\operatorname{Im}t|}$. Every time derivative series converges locally uniformly too.

At any fixed $\lambda\ne\varphi$ the high modes eventually satisfy $|\tau|\ge|\lambda-\varphi|q/2$ and $|p|+q=O(q)$. Since $\|v(\tau)\|=O((1+|\tau|)^{-1})$, the phase gradient series of the state converges absolutely. This uses the same event of finite coefficient sum for all slopes.

To see rank two in a single state snapshot, look at the coefficient of $\partial_a U_\lambda\times\partial_b U_\lambda$ at $(1,1)$. The only contributing modes are $(1,0),(0,1)$, since the high vertical indices are nonzero multiples of four of magnitude greater than two. The coefficient is a nonzero multiple of $v(1)\times v(\lambda)$ for irrational $\lambda$, by the ratio of the first two entries in the transfer formula.

For the scalar pair $x(t_1),x(t_2)$ let $h=t_2-t_1\ne0$. At $(s,1)$ for $s=1,2$ the phase Jacobian determinant has coefficient equal to a nonzero factor times

$$
H(s)H(\lambda)\big(e^{i\lambda h}-e^{ish}\big).
$$

These two coefficients cannot both vanish. That would give $e^{ih}=e^{i\lambda h}=1$, impossible for irrational $\lambda$. An open planar patch gives the dimension lower bound. Keeping more observations retains it by projection, and the $C^1$ parametrization gives the matching upper bound.

## 21.2 · Interpolation inside a fixed frequency band

Fix $m,L$ and write $d=m(L+1)$. Work uniformly on any nonempty compact set $K$ of tuples of distinct times. For $1/4\le\nu\le2$ define the complex column

$$
A_{\mathbf t}(\nu)=H(\nu)
\big((i\nu)^k e^{i\nu t_j}\big)_{j,k}
\in\mathbb C^d .
$$

We claim that for every sufficiently large $n$, at every $\mathbf t\in K$, the block of index $n$ supplies $d$ columns forming a matrix whose smallest singular value is bounded below by $c_K>0$. The bound can depend on $m,L$.

First let $R\ge1$ bound all $|t_j|$ on $K$ and choose $\eta=1/(2dR)$. The ideal frequencies $\nu_b=1/2+b\eta$ for $0\le b<d$ are inside $[1/2,1]$. The associated matrix is a confluent Vandermonde matrix up to invertible operations. Indeed if a linear combination of its columns with coefficients $c_b$ vanishes, form

$$
P(z)=\sum_{b=0}^{d-1} c_b H(\nu_b) z^b.
$$

At each $z_j=e^{i\eta t_j}$ the row equations, after removal of the common phase $e^{it_j/2}$, assert that $(z\,d/dz)^kP(z_j)=0$ for $0\le k\le L$. This follows by the invertible triangular change from the polynomials $(i\nu_b)^k$ in $b$ to $b^k$. The nodes are nonzero and distinct since $\eta |t_j-t_{j'}|\le1$ for every pair. Each node therefore has multiplicity at least $L+1$. The degree bound forces $P=0$, so all $c_b$ vanish. Compactness gives a uniform positive lower singular value. It persists under sufficiently small perturbations of the frequencies, which we can take smaller than $\min(\eta/3,1/8)$.

In the block $n$, the fractional parts of $\varphi q_{n\ell}$ run through a translate of those of $4\varphi\ell$ for $|\ell|\le n$. Their largest circular gap tends to zero by density of irrational rotation and compactness of the circle. Taking an integer $p$ for each desired frequency, we can thus approximate every $\nu_b$ within the chosen tolerance for all large $n$. The perturbed frequencies remain in $[1/4,2]$, so the selected labels are present and distinct. This proves the claim.

The available separations and singular values can be arbitrarily small as the number of observations grows or two times approach each other. No uniform conditioning in these limits is needed.

## 21.3 · All time patterns for a single realization

Use the unscaled scalar response in (21.1). For each time pattern let $\mu_{\mathbf t}$ be its jet law under Haar area $\sigma$. Its characteristic function is

$$
\widehat\mu_{\mathbf t}(\xi)
=\int_{\mathbb T^2} e^{-i\xi\cdot J_{\mathbf t,L}(\theta)}\,d\sigma(\theta),
\qquad \xi\in\mathbb R^d .
$$

Expectations below average the Gaussian coefficients. We prove that, for every $N>0$,

$$
\sup_{\mathbf t\in K}\mathbb E|\widehat\mu_{\mathbf t}(\xi)|^2
\le C_{K,N}(1+|\xi|)^{-N}.
\tag{21.3}
$$

This sharpens the two-point argument of [Section 13.3](13-volume.md#thm-volume-fourier) in a special setting. A transverse increment alone suffices here.

For two nearby phases take short differences $s=a-a'$ and $r=b-b'-\varphi s$. For $r\ne0$ small, choose $n$ so that $1\le Q_n|r|<2$. By making the phase neighborhood small enough, $n$ meets the interpolation threshold and $|s|<1/16$. For every selected label in that block, $\nu=p+\varphi q$ and

$$
p(a-a')+q(b-b')=\nu s+qr,\qquad
5/8\le|\nu s+qr|\le21/8.
$$

Indeed $|q/Q_n-1|\le n/2^n\le1/4$. Thus $|1-e^{-i(\nu s+qr)}|$ is uniformly bounded below. For each of the selected Gaussian labels the contribution to the real projection of the jet difference onto $\xi$ is

$$
e^{-\sqrt n}\operatorname{Re}\left(
Z_{n\ell p}\, e^{i(pa+qb)}
(1-e^{-i(\nu s+qr)})\,\xi\cdot A_{\mathbf t}(\nu)\right).
$$

The variance of $\operatorname{Re}(Zc)$ for such a label is $|c|^2$. Independence, the chord estimate and the lower singular value give a variance lower bound $c_K e^{-2\sqrt n}|\xi|^2$ for the sum of these contributions. All other labels are independent. For **every** $\gamma>0$ one has $e^{-\sqrt n}\ge c_\gamma |r|^\gamma$ by the choice of $n$. Consequently

$$
\left|\mathbb E e^{-i\xi\cdot
(J_{\mathbf t,L}(\theta)-J_{\mathbf t,L}(\theta'))}\right|
\le \exp(-c_{K,\gamma}|\xi|^2|r|^{2\gamma}).
\tag{21.4}
$$

At $r=0$ the trivial bound one suffices. Partition the torus into finitely many cells small enough for this estimate to hold within each cell. Bound the square of the sum of the cell integrals by their number times the sum of squared moduli. Expanding each square and taking expectations leaves the integral of the right side of (21.4). The change of differences to $(s,r)$ has determinant one, $s$ ranges over a bounded interval, and for $|\xi|\ge1$ the integral in $r$ is at most $C|\xi|^{-1/\gamma}$ by rescaling. This proves (21.3).

### Including the uncountable set of time tuples

Exhaust the distinct tuples by the compact sets $K_b$ given by $|t_i|\le b$ and pairwise separations at least $1/b$, $b=1,2,\ldots$. On any such $K_b$ fix a desired integer decay power $A\ge1$. For dyadic $R\ge2$ cover the product of $K_b$ and the shell $R\le|\xi|\le 2R$ by a net of mesh $R^{-A-3}$ centered there. Its size is at most $C R^{(A+4)(m+d)}$. By (21.3) and Markov's inequality the probability that some net value has modulus exceeding $R^{-A}$ is at most

$$
C_{b,N}R^{(A+4)(m+d)+2A-N}.
$$

Choose $N$ so that the exponent is negative and sum over dyadic shells. Almost surely all sufficiently fine nets obey the asserted decay. On the finite coefficient sum event the Lipschitz bound in $(\mathbf t,\xi)$ on a shell is $C_F(1+R)$, by the bounded time derivatives of the jets. Interpolation gives

$$
\sup_{\mathbf t\in K_b}|\widehat\mu_{\mathbf t}(\xi)|
\le C_{F,b,A}(1+|\xi|)^{-A}.
\tag{21.5}
$$

All these conclusions hold on one probability-one event by countable intersection over $m,L,b,A$.

The decay in (21.5) holds also for every time partial derivative. Indeed all time derivatives of total order $j$ are bounded by $C_{F,j}(1+|\xi|)^j$ by direct differentiation. Suppose a derivative of order $j$ has rapid decay on each compact set. On $K_b$ take its forward difference quotient in any one time, staying in $K_{2b}$ for sufficiently small step $h$. The quotient is bounded by twice the larger compact's rapid bound divided by $h$, and the derivative error by $C_{F,j}h(1+|\xi|)^{j+2}$. Taking $h=(1+|\xi|)^{-A-j-3}$ and using sufficiently high decay power for the quotient proves the induction step.

Fourier inversion now gives the claimed densities. Arbitrary joint derivatives follow by dominated convergence. Each density at a fixed tuple has compact support since its defining map is continuous on the torus.

### Returning to the circuit

Choose one realization with all the properties above. Set $f=cF$ with $c>0$ small enough to satisfy the central-region bound in [Section 1](01-system.md#eq-response). The conclusions for jets are preserved by dilation. In this branch

$$
y=\frac{x'+1.12x}{1.4},\qquad
z=\frac{x''+2.12x'-0.28x}{1.4},\qquad
f_t=\frac{D(\partial_t)x}{1.4}.
$$

Thus $(x,y,z,f_t)$ is an invertible linear transformation of the jet through order three, with constant determinant $1/1.4^3$. Marginalizing a smooth compactly supported density also covers state snapshots alone. The supports of the observation laws are exactly the phase images, since Haar area has full support. A continuous density of mass one is positive on a nonempty open set whose closure is the support. Unique ergodicity and density of irrational phase orbits identify these laws and supports for continuous-time translation of every pattern along any one steady solution.

Projection onto the phases conjugates the stationary graph flow to an isometric translation. Its time maps have zero topological entropy, and so do their continuous observation factors. The exponential estimate for nearby states at equal phases is [equation (1.2)](01-system.md#eq-decay). This completes the proof of Theorem 21.1. ∎

## 21.4 · What can be predicted?

<a id="cor-delay-prediction"></a>

### Corollary 21.2 · Exact prediction and the cost of precision

At $\lambda=\varphi$, assume the phase is initially unknown with Haar law and the chosen drive profile is known. A finite record of $x$ at prescribed times cannot determine $x$ exactly at a distinct prescribed time. Every Borel prediction rule has probability zero of exact success. This remains true given all three circuit coordinates and the input at each recorded time. The infinite discrete past of $x$ at step $1/4$ determines both angles and hence the whole future.

**Finite records.** For any finite observation vector $Y$ of the indicated form and the target $Z=x(t)$ at a new time, the joint law has a density by Theorem 21.1. The graph of any Borel rule has zero joint probability by Fubini. More precisely, for almost every observed value $y$ the conditional density is smooth and equal to $p_{Y,Z}(y,z)/p_Y(y)$. The same conclusion holds for any fixed finite order of the measured jets. In particular a finite vector of delays never gives an injective phase reconstruction, even on a full-measure Borel subset. Such an injection would have a measurable inverse there and permit exact prediction.

**Infinite past.** For the fixed realization write the absolutely convergent expansion at phase $\theta=(a,b)$ in the form

$$
x(t)=\sum_{p,q} c_{p,q}\,e^{i(pa+qb)}e^{i(p+\varphi q)t},
\qquad C_x=\sum_{p,q}|c_{p,q}|<\infty .
$$

The coefficients $c_{1,0}$ and $c_{0,1}$, with indices $(1,0)$ and $(0,1)$, are nonzero by (21.2) and the transfer multiplier. With $h=1/4$ the two averages

$$
\lim_{N\to\infty}\frac1N\sum_{n=0}^{N-1}
x(-nh)e^{i\nu nh},
\qquad \nu=1,\varphi,
$$

equal respectively $c_{1,0}e^{ia}$ and $c_{0,1}e^{ib}$. Indeed distinct frequencies within the band remain distinct modulo $2\pi/h$, and irrationality ensures they come from distinct lattice points. Absolute convergence permits termwise averaging. These limits recover the two angles for **every** phase.

This sampling step also realizes Haar averages along each discrete orbit, since $(p+\varphi q)/4$ cannot be a multiple of $2\pi$ for a nonzero integer pair. The left side is nonzero algebraic while a nonzero multiple of $2\pi$ is transcendental.

**An explicit approximate predictor.** Using $m$ samples through the present, put

$$
\widehat x_m(h)=\sum_{k=1}^m (-1)^{k+1}\binom mk x((1-k)h).
$$

On a frequency $\nu$ the error multiplier at the forecast time is $(1-e^{-i\nu h})^m$. At $h=1/4$ this gives the uniform bound

$$
|x(h)-\widehat x_m(h)|
\le C_x(2\sin(1/4))^m < C_x\,2^{-m}.
\tag{21.6}
$$

Measurement errors bounded by $\delta$ add at most $(2^m-1)\delta$, the exact worst-case amplification for this linear rule. The bound concerns extrapolation by one step. The finite joint densities can concentrate in extremely thin regions as $m$ increases. They imply neither independence nor a positive lower bound on the error that is uniform in $m$. ∎

## 21.5 · Every finite family of linear measurements

<a id="thm-delay-distributions"></a>

### Theorem 21.3 · Integrals, derivatives and combinations

The same drive can be chosen to satisfy the following assertion simultaneously for every $d\ge1$ and every linearly independent family $T_1,\ldots,T_d$ of real compactly supported distributions on the time line. At $\lambda=\varphi$, the observation

$$
Y(\theta)=\big(T_1(x),\ldots,T_d(x)\big)
$$

has a smooth compactly supported density $p_Y$ under Haar phase area. In addition, for **every** $y$ with $p_Y(y)>0$, the set of compatible phases

$$
\{\theta\in\mathbb T^2:Y(\theta)=y\}
$$

has Haar area zero and Hausdorff dimension two.

Here a distribution acts linearly and continuously on smooth functions, using a bounded interval and a finite number of derivatives. Examples include point values, derivatives, time averages over intervals and integrals against signed measures with compact support. Measurements of the other state components and the drive can be written as measurements of $x$ by Section 21.3. Independence refers to the resulting functionals on smooth scalar functions. It is necessary, since any linear relation would confine the observation to a hyperplane. This also covers a prescribed prediction target whose functional lies outside the linear span of the past measurements. The graph argument in Corollary 21.2 applies even when the time windows overlap.

### A uniform estimate for entire functions

For a real compactly supported distribution $T$ put $g_T(\nu)=T(e^{i\nu t})$, using the complex-linear extension. This is entire and $g_T(-\nu)=\overline{g_T(\nu)}$ on the real axis. Indeed on a compact interval containing the support in its interior, the Taylor series in $\nu$ converges locally uniformly together with every fixed finite number of derivatives in $t$. The finite order bound

$$
|T(u)|\le C\max_{0\le j\le l}\ \sup_{|t|\le D}|u^{(j)}(t)|,\qquad D\ge1,
$$

gives $|g_T^{(k)}(0)|\le C(1+k)^l D^k$ by testing on $(it)^k$. If $g_T$ vanishes on an interval, the identity theorem implies that $T$ annihilates all polynomials. Approximating the $l$-th derivative of a smooth function uniformly on $[-D,D]$ by polynomials and integrating with matching initial data gives polynomial approximation through order $l$. Thus $T=0$.

For an integer $B\ge2$ let $\mathcal G_B$ consist of entire functions with the above conjugation symmetry and

$$
|g^{(k)}(0)|\le B^{k+1}\quad(k\ge0),\qquad
\max_{1/2\le\nu\le1}|g(\nu)|\ge1/B .
$$

For each fixed independent family, all functions $g=\sum_j u_jg_{T_j}$ with $1\le |u|\le2$ belong to a common class. The upper bounds follow from the finite orders, and the maximum on the interval has a positive minimum on that compact annulus by independence and the preceding injectivity argument.

In the unscaled response let $X_g(\theta)$ be the sum obtained from $x(0)$ by multiplying each Fourier coefficient by $g(p+\varphi q)$. This is real by symmetry. For $g=g_T$ it is exactly $T(x)$ by convergence of the series through every finite order in time. For $k\in\mathbb Z^2$ and $R\ge2$ consider

$$
\Psi_{R,k}(g)=\int_{\mathbb T^2}
e^{-ik\cdot\theta-iR X_g(\theta)}\,d\sigma(\theta).
$$

We claim that for all large $R$, uniformly over $g\in\mathcal G_B$ and all $k$,

$$
\mathbb E|\Psi_{R,k}(g)|^2
\le C_B\exp\big(-c_B(\log R)^2\big).
\tag{21.7}
$$

The Taylor coefficient bounds give a uniform derivative bound on $[-2,2]$. Thus in each sufficiently large block, there is a frequency $\nu$ with $|H(\nu)g(\nu)|\ge c_B>0$, by the uniform approximation of frequencies in Section 21.2 and the positive minimum of $|H|$ on the band. In the small phase cells of Section 21.3, choose the block by $1\le Q_n|r|<2$, shrinking cells so the threshold holds. The selected label yields variance at least $c_B R^2 e^{-2\sqrt n}$ for the random part of the exponent difference. The extra phase character has modulus one. If $n\le(\log R)^2/4$, Gaussian averaging therefore gives at most $\exp(-c_B R)$. All remaining $r$ lie within $C\exp(-c(\log R)^2)$ of zero by the definition of $Q_n$. Integration and the same finite cell inequality prove (21.7).

### A net small enough for all distributions

Fix positive integers $A,M$. Put $\delta=R^{-A-3}$. The class $\mathcal G_B$ on $[-2,2]$ has a uniform $\delta$-net centered in the class with log cardinality at most

$$
C_{A,B}\frac{(\log R)^2}{\log\log R}
$$

for all large $R$. To see this, expand $g(2z)$ for $|z|\le1$. Its coefficients are bounded by $B(2B)^j/j!$. The tail after $J=\lceil C_{A,B}\log R/\log\log R\rceil$ terms is at most $\delta/4$ if the constant is large enough, by $j!\ge(j/e)^j$ and geometric summation of the tail. Quantize real and imaginary parts of the retained coefficients in cells of side $R^{-A-4}$. They all lie in a bounded disk depending only on $B$, and the total variation within a cell of coefficient vectors contributes at most $\sqrt2 J R^{-A-4}<\delta/2$. Choose a representative of the class in each occupied cell. The logarithm of the number of cells is $O_{A,B}(J\log R)$.

For dyadic $R$, apply Markov's inequality at level $R^{-A}$ to (21.7), take the union over the net and $|k|_\infty\le R^M$, and sum over the dyadic scales. The log net size is $o((\log R)^2)$, and the polynomial factors from the threshold and phase characters contribute only $O_{A,M}(\log R)$ to the logarithm. The sum is finite. The Lipschitz bound in $g$ for $\Psi_{R,k}$ is $R$ times the finite absolute coefficient sum of the unscaled response. It follows almost surely that

$$
\sup_{g\in\mathcal G_B,\ |k|_\infty\le R^M}|\Psi_{R,k}(g)|
\le C_{F,A,B,M} R^{-A}
$$

for dyadic $R$. Intersect over the integers $A,B,M$ and with the event of Theorem 21.1. The factor $c$ from the final rescaling can be absorbed into the function $g$, enlarging $B$.

For any family in the theorem put

$$
\Phi_k(\xi)=\int e^{-ik\cdot\theta-i\xi\cdot Y(\theta)}\,d\sigma(\theta).
$$

Writing $\xi=Ru$ for dyadic $R$ and $1\le |u|\le2$ gives, for every $A,M\ge1$,

$$
|\Phi_k(\xi)|\le C_{Y,A,M}(1+|\xi|)^{-A}
\quad\text{if}\quad |k|_\infty\le(1+|\xi|)^M .
\tag{21.8}
$$

We used a larger integer exponent for the phase character cutoff to absorb constant factors. In particular $k=0$ gives the smooth density by Fourier inversion. Compact support follows from the continuity of $Y$. The estimate for the other characters will locate the phases that give a prescribed observation.

## 21.6 · A full-dimensional set of phases at each positive density value

For a fixed family and $p_Y(y)>0$ let $\rho_y$ be the limiting phase probability measure obtained by conditioning Haar area on $Y\in B(y,\epsilon)$ as $\epsilon\downarrow0$. This limit exists for **every** such $y$. In fact each weighted pushforward $Y_*(e^{-ik\cdot\theta}\sigma)$ has a continuous density by (21.8) for fixed $k$. Taking the ratio of the two ball integrals and passing to the limit gives the Fourier coefficients

$$
\widehat\rho_y(k)=
\frac{1}{(2\pi)^d p_Y(y)}\int_{\mathbb R^d} e^{i\xi\cdot y}\Phi_k(\xi)\,d\xi .
\tag{21.9}
$$

Compactness provides weak subsequential limits, and trigonometric polynomials determine a measure on the torus, so the limit is unique. By continuity it is supported on $Y^{-1}(y)$. That set has zero area since $Y$ has a density.

Fix a small $\tau>0$ and an integer $N\ge2$. Split the integral in (21.9) at $|\xi|=N^\tau$. On the outer region use (21.8) with $M\ge1/\tau$ and $A>d+3/\tau$. The integral there is $O(N^{-3})$ uniformly for $|k|_\infty\le N$. On the inner region use Parseval in the **phase** variables,

$$
\sum_{k\in\mathbb Z^2}|\Phi_k(\xi)|^2
=\int_{\mathbb T^2}|e^{-i\xi\cdot Y(\theta)}|^2\,d\sigma(\theta)=1 .
$$

The triangle inequality for the Euclidean norm of the vector of integrals gives

$$
\left(\sum_{|k|_\infty\le N}|\widehat\rho_y(k)|^2\right)^{1/2}
\le C_{Y,y,\tau}\big(N^{\tau d}+N^{-2}\big).
\tag{21.10}
$$

Thus the sum of squares grows more slowly than any prescribed positive power of $N$.

For clarity, let $F_N(t)=N^{-1}|\sum_{j=0}^{N-1} e^{ijt}|^2$. Its Fourier coefficients lie in $[0,1]$ and vanish for $|j|\ge N$. For $|t|\le1/N$ each term in the sum has real part at least $\cos 1$, hence $F_N(t)\ge N\cos^2 1$. Integrate the product of these kernels in the two coordinate differences against $\rho_y\times\rho_y$. The Fourier expansion and (21.10) imply, for every $\epsilon>0$,

$$
(\rho_y\times\rho_y)\{\operatorname{dist}(\theta,\theta')\le1/N\}
\le C_{\epsilon,Y,y} N^{-2+\epsilon}.
$$

Summing on dyadic scales with $\epsilon<2-s$ gives finite $s$-energy for every $0<s<2$. The potential $\int\operatorname{dist}(\theta,\theta')^{-s}\,d\rho_y(\theta')$ is then bounded on some subset of positive $\rho_y$-mass. Balls of radius $r$ centered there have mass at most $Cr^s$, so any ball cover of that subset has a positive lower bound on the sum of the $s$-powers of the radii, by recentering and doubling radii. Its dimension is at least $s$. Letting $s$ approach two proves Theorem 21.3. ∎

For example, even after one million exact consecutive scalar samples at step $1/4$, almost every record leaves a set of phases of Hausdorff dimension two. The infinite history singles out exactly one phase by Corollary 21.2. In fact, for Haar-almost every starting phase, the nested sets of compatible phases have Hausdorff dimension two at **every** finite length, by countable intersection. Yet their diameters tend to zero. They are compact and their intersection is a singleton, so any sequence of pairs staying a fixed distance apart would have a subsequential limit of two distinct points in the intersection.

## 21.7 · Scope and related work

**Time and phase regularity.** The scalar response as a function of the two phases cannot be Hölder of any positive exponent. Otherwise the rectangle covering in [Section 1](01-system.md) would bound every scalar delay image by $1+1/\alpha$ for one fixed $\alpha>0$, contradicting Theorem 21.1 for large $m$. The drive also fails every such Hölder bound, since the stable convolution preserves it. Time analyticity is compatible with this roughness. Exact measurements throughout an interval determine the full analytic signal by the identity theorem.

**Which spectrum?** The temporal frequencies are countably many lines. In (21.2) their closure almost surely consists of $[-2,-1/4]\cup[1/4,2]$, by the same rotation argument as in Section 21.2 applied to every interior point of the positive band and nonvanishing of every Gaussian coefficient almost surely. For closure equal to the full interval $[-2,2]$, replace the lower cutoff $1/4$ in $P_{n\ell}$ by zero. The same proof applies, since the original interpolation columns remain present and each label still lies in the band. In either version band limitation is special to one ratio. Boundedness of both $p+\lambda q$ and $p+\lambda' q$ on the Fourier support for two different ratios would bound $q$ by subtraction and then $p$ as well. This leaves only finitely many modes.

**Delay embeddings.** For the step $1/4$ the torus map is aperiodic. The theorem of Gutman, [*Takens' embedding theorem with a continuous observable*](https://arxiv.org/abs/1510.05843), gives an embedding by five successive scalar readings for a generic continuous observable on this two-dimensional torus. The particular continuous observable constructed here fails even almost-everywhere injectivity for every finite choice of times. The observable and its regularity are essential to the conclusion.

**Methods.** Fourier bounds for occupation measures of Gaussian fields have a substantial literature, including Shieh and Xiao, [*Images of Gaussian random fields: Salem sets and interior points*](https://doi.org/10.4064/sm176-1-3). Here the interpolation in a fixed band supplies the variance estimate for arbitrarily many derivatives and times of one physical output. Prediction of band-limited sequences has its own literature, for example Dokuchaev, [*On predictors for band-limited and high-frequency time series*](https://arxiv.org/abs/1112.0100). The estimate (21.6) is a direct finite-difference calculation for absolutely summable lines. These comparisons do not establish priority for the combined construction.

---

[← Velocity samples](20-velocity.md) · [Article contents](README.md) · [Infinite memory →](22-memory.md)
