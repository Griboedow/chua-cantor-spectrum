# 4. Prescribing a compact set of exceptional directions

[Article contents](README.md) · Section 4 of 19

We now allow the exceptional set to have positive dimension. The same realization of a random Fourier series works for every direction, including all the points of the prescribed compact set.

<a id="thm-random"></a>

### Theorem 4.1 · A common dimension on a prescribed set

Let $1/2<\alpha<1$. Let $E\subset\mathbb R$ be nonempty and compact, with equal lower and upper box dimensions $d<2(1-\alpha)$. Put $\beta=\alpha+d/2$. There exists an arbitrarily small scalar $C^{0,\alpha}(\mathbb T^2)$ input $f$ in the third channel such that the phase image $S_\lambda=U_\lambda(\mathbb T^2)$ satisfies

$$
\dim_H S_\lambda
=\underline{\dim}_{B} S_\lambda
=\overline{\dim}_{B} S_\lambda
=\begin{cases}
1+1/\beta,&\lambda\in E,\\
2,&\lambda\notin E.
\end{cases}
$$

The response map is $C^1$ for every $\lambda\notin E$. For irrational $\lambda$ the conclusions about dimensions hold for the trajectory closure of the steady response at any initial phase.

## 4.1 · The profile and the upper bounds

Write $Q_n=2^n$ and set

$$
P_n=\{p\in\mathbb Z:\ \min_{\lambda\in E}|p+Q_n\lambda|\le 1/2\},
\qquad N_n=|P_n|,\qquad
b_n=\frac{Q_n^{-\alpha}}{n\sqrt{N_n}}\quad(n\ge 2).
$$

The grid intervals defining $P_n$ cover $E$ and each interval of length $Q_n^{-1}$ meets at most three of them. Thus $N_n=Q_n^{d+o(1)}$. Use mutually independent complex variables $Z_k$ and $Z_{n,p,k}$, each with real and imaginary parts independent and uniform on $[-1,1]$. For $(a,b)\in\mathbb T^2$ take

<a id="eq-rnd-profile"></a>

$$
\begin{aligned}
f(a,b)&=\cos b+\operatorname{Re}\sum_{k\ge1}2^{-k} Z_k e^{ika}
+\sum_{n\ge2} f_n(a,b), \\
f_n(a,b)&=b_n\operatorname{Re}
\sum_{p\in P_n}\sum_{k=1}^n
2^{-k} Z_{n,p,k}\exp\!\big(i((p+k)a+Q_n b)\big).
\end{aligned}
\tag{4.1}
$$

Even when frequencies coincide the labels stay independent. The series converges absolutely and uniformly for all realizations since $\sum_n b_n N_n<\infty$. We use the linear convolution $U_\lambda(\theta)=\int_0^\infty e^{Bt}e_3 f(\theta-t(1,\lambda))\,dt$ throughout the proof. A final constant rescaling puts the response inside the central branch for every $\lambda$ and leaves the dimensions unchanged.

Almost surely $\|f_n\|_\infty\le C Q_n^{-\alpha}$ with a finite random constant $C$. Indeed, at any fixed argument the sum of the squared bounds of the independent centered real summands is $O(b_n^2 N_n)$. Hoeffding's inequality gives a tail bounded by $2\exp(-c n^2)$ at threshold $Q_n^{-\alpha}$. Both coordinate degrees are $\le C_E Q_n$. Bernstein's inequality for trigonometric polynomials in each variable bounds the gradient by $C'_E Q_n\|f_n\|_\infty$. A grid of $O_E(Q_n^2)$ points therefore captures at least half the supremum. The union bound and Borel–Cantelli prove the assertion. Summing $C Q_n^{-\alpha}\min(1,Q_n|\Delta\theta|)$ proves $f\in C^{0,\alpha}$. In particular the convolution gives, simultaneously for all slopes,

<a id="eq-rnd-continuity"></a>

$$
\|U_\lambda-U_{\lambda'}\|_\infty\le C_f|\lambda-\lambda'|^\alpha,
\qquad C_f=[f]_\alpha\int_0^\infty t^\alpha\|e^{Bt}e_3\|\,dt<\infty .
\tag{4.2}
$$

Write $v(\xi)=(i\xi I-B)^{-1}e_3$ and $D(s)=\det(sI-B)$. Directly,

<a id="eq-rnd-v"></a>

$$
v(\xi)=D(i\xi)^{-1}
\begin{pmatrix}1.4\\i\xi+1.12\\(i\xi+1)(i\xi+1.12)-1.4\end{pmatrix},
\qquad \|v(\xi)\|\le C(1+|\xi|)^{-1}.
\tag{4.3}
$$

The response to $f_n$ has supremum bounded by

$$
C b_n\sum_{k=1}^n2^{-k}
\sum_{p\in P_n}(1+|p+k+\lambda Q_n|)^{-1}
\le C_E n b_n=Q_n^{-\beta+o(1)}
$$

uniformly in $\lambda$, by the harmonic sum over distinct integers. Bernstein's inequality and summation give every Hölder exponent $\gamma<\beta$ with $0<\gamma<1$. The derivative along $(1,\lambda)$ is bounded by the equation. Covering the parameter torus with parallelograms of sides $\varepsilon$ along the flow and $\varepsilon^{1/\gamma}$ along $(0,1)$ yields the upper bound $1+1/\beta$ on letting $\gamma$ increase to $\beta$.

For $\lambda\notin E$ all sufficiently high blocks have $|p+k+\lambda Q_n|\ge \frac12\operatorname{dist}(\lambda,E)Q_n$. The gradient series converges absolutely by $\sum_n b_nN_n<\infty$. To see rank two somewhere, take $\ell\in\{1,2\}$ with $\ell\ne\lambda$. The coefficient of $\partial_a U_\lambda\times\partial_b U_\lambda$ at $(\ell,1)$ is a nonzero scalar multiple of $v(\ell)\times v(\lambda)$ almost surely. Indeed, the only contributing pair is $(\ell,0),(0,1)$, since the large vertical frequencies are multiples of four. The first two entries in [(4.3)](04-random.md#eq-rnd-v) show noncollinearity. The probability-one requirement here is just $Z_1 Z_2\ne0$, independent of the slope. A regular patch gives the lower bound two.

## 4.2 · A simultaneous small-ball estimate

For the lower bound on $E$ we need probability estimates for many pairs of phase points at once. In particular, applying a separate almost sure statement at each fixed slope would not suffice. Write $|\cdot|_{\mathbb T}$ for circular distance from zero and use normalized Haar area on $\mathbb T^2$. Constants in the next lemma may depend on $E,\alpha,m,\gamma$. Fix $\beta<\gamma<1$ and an integer $m\ge1$.

<a id="lem-rnd-separated"></a>

### Lemma 4.2 · Joint bounds for separated pairs

There are positive constants $A,C,c$ such that the following holds for $0<\rho<1/2$ and $0<h\le c\rho^A$. Take $m$ pairs $\theta_j=(a_j,b_j)$, $\theta'_j=(a'_j,b'_j)$ of torus points with $|a_j-a_l|_{\mathbb T}\ge\rho$ for $j\ne l$ and $\|\theta_j-\theta'_j\|_\infty\le h$ in circular coordinates. For $\lambda\in E$ put $s_j=a_j-a'_j$ and $r_j=b_j-b'_j-\lambda s_j$ using the short signed differences. For $u>0$ one has

<a id="eq-rnd-joint"></a>

$$
\begin{aligned}
&\mathbb P\bigl\{\|U_\lambda(\theta_j)-U_\lambda(\theta'_j)\|\le u
\ \text{for all }1\le j\le m\bigr\}
\\
&\qquad\le C\rho^{-A}
\prod_{j=1}^m \min\left(1,
\frac{u^3}{\max(|s_j|,|r_j|^\gamma)^3}\right).
\end{aligned}
\tag{4.4}
$$

A zero denominator gives a factor one.

**Proof.** Set $t_j=\max(|s_j|,|r_j|^\gamma)$. Keep only indices with $t_j>u$. For a retained index with $|s_j|\ge |r_j|^\gamma$ choose the low frequency family $p=q=0$ in [(4.1)](04-random.md#eq-rnd-profile) with block amplitude one. Otherwise choose $q=Q_n$ so that $1\le q|r_j|<2$ and choose $p\in P_n$ with $|\xi|=|p+\lambda q|\le1/2$. In this case $n\ge6m$ by taking $c$ small enough, and $b_n\ge c_\gamma |r_j|^\gamma$ since $b_n=Q_n^{-\beta+o(1)}$.

Expose just the first $6m$ complex variables in each chosen family, counting repeated families once, and condition on all other variables. We show that the real linear map from these variables to the retained response differences, each divided by its $t_j$, has a right inverse of norm $\le C\rho^{-C_m}$ for some finite $C_m$. The construction separates the pairs even when they use identical or very different blocks.

Write $z=e^{ia}$, $\Phi=pa+qb$ and $L=z\,d/dz$. For a polynomial $P(z)=\sum_{k=1}^{6m} P_k z^k$ vary the chosen complex variables by $2^k D(i(\xi+k))P_k$. By [(4.3)](04-random.md#eq-rnd-v), before taking real parts and multiplying by the block amplitude the resulting change at $(a,b)$ is

$$
e^{i\Phi} T_\xi (P,LP,L^2P)^{\mathsf T}(z).
$$

The matrix $T_\xi$ sends the powers $1,k,k^2$ to the three numerator polynomials in [(4.3)](04-random.md#eq-rnd-v) at $\xi+k$. It is triangular with diagonal $1.4,i,-1$ and has uniformly bounded inverse for $|\xi|\le1/2$. The same representation applies to the low family with $\xi=0$.

For a target $j$ write $z_l=e^{ia_l}$, $z'_l=e^{ia'_l}$ and use

$$
H_j(z)=\prod_{l\ne j}(z-z_l)^3(z-z'_l)^3,\qquad
P_{j,\nu}(z)=z(z-z_j)^\nu H_j(z).
$$

For $0\le\nu\le3$ the degree is at most $6m$, all coefficients are bounded in terms of $m$, and the variation vanishes at both endpoints of every other pair. Moreover $|H_j(z_j)|\ge c_m\rho^{6(m-1)}$ since $h\le\rho/2$. For the high family use $\nu=0,1,2$. The three columns of jets $(P,LP,L^2P)^{\mathsf T}(z_j)$ are triangular with diagonal $\nu!z_j^{\nu+1}H_j(z_j)$. The difference of the endpoint columns, after removing $T_\xi$, is this jet matrix multiplied by $e^{i\Phi_j}-e^{i\Phi'_j}$ plus an error of norm $O_m(h)$. The scalar has modulus bounded below since $\Phi_j-\Phi'_j=qr_j+\xi s_j$ modulo $2\pi$.

For the low family use $\nu=1,2,3$ and divide the endpoint difference by $s_j$. The resulting matrix after removing $T_0$ has columns $i(LP,L^2P,L^3P)^{\mathsf T}(z_j)+O_m(h)$, with the same triangular diagonal up to a factor $i$. In both cases the unperturbed inverse norm is $O_m(\rho^{-18(m-1)})$ by the determinant bound. Taking $A$ sufficiently large and $c$ small absorbs the errors. The block amplitude in the high case and the removed $|s_j|$ in the low case are at least a constant times $t_j$. All coefficient variations have bounded norm before inversion. Thus the complex construction solves arbitrary real target vectors with the claimed norm bound, by taking real and imaginary parts of the coefficient variations. Adding these solutions over $j$ gives the right inverse.

By Cauchy–Binet a square minor of full row size has absolute determinant at least $c_m\rho^{C'_m}$ for a finite $C'_m$. The number of exposed real variables is at most $12m^2$. Conditioning also on the variables outside the minor and using the bounded joint density of the remaining independent coordinates gives [(4.4)](04-random.md#eq-rnd-joint) after enlarging $A$. ∎

## 4.3 · One realization for every slope

Let $d_\gamma=1+1/\gamma<3$. On any fixed bounded square in the $(s,r)$ plane,

<a id="eq-rnd-integral"></a>

$$
\int\min\left(1,\frac{u^3}{\max(|s|,|r|^\gamma)^3}\right)\,ds\,dr
\ \le C_\gamma u^{d_\gamma}.
\tag{4.5}
$$

Indeed, sublevel sets of $\max(|s|,|r|^\gamma)$ have area at most $4u^{d_\gamma}$ at level $u$, and summing the dyadic shells above $u$ is geometric. The coordinate change from short differences to $(s,r)$ has absolute Jacobian one.

Fix $0<\tau<d_\gamma$ and take $m$ so large that $m(d_\gamma-\tau)>2/\alpha$. For $j$ sufficiently large put

$$
\varepsilon_j=2^{-j},\qquad \rho_j=(j+1)^{-2},\qquad
h_j=c\rho_j^A
$$

with the constants of Lemma [4.2](04-random.md#lem-rnd-separated). Write $\sigma$ for normalized Haar area. For a fixed $j$ abbreviate these scales by $\varepsilon,\rho,h$, and put

$$
M_{\lambda,u}(\theta)=\sigma\{\theta':
\|\theta'-\theta\|_\infty\le h,\quad
\|U_\lambda(\theta')-U_\lambda(\theta)\|\le u\}.
$$

Let $\mathcal R$ consist of tuples $(\theta_1,\ldots,\theta_m)$ with first angles pairwise at circular distance at least $\rho$. Tonelli's theorem, Lemma [4.2](04-random.md#lem-rnd-separated) and [(4.5)](04-random.md#eq-rnd-integral) give

<a id="eq-rnd-moment"></a>

$$
\mathbb E\int_{\mathcal R}\prod_{l=1}^m M_{\lambda,3\varepsilon}(\theta_l)
\,d\sigma^m
\le C\rho^{-A}\varepsilon^{m d_\gamma},\qquad \lambda\in E .
\tag{4.6}
$$

If the set where $M_{\lambda,3\varepsilon}>\varepsilon^\tau$ has area greater than $4m\rho$, at least $\rho^m$ of the product area in $\mathcal R$ consists entirely of such points. This follows by choosing the points successively, discarding at most $m$ angular strips of width $2\rho$ at each step. Markov's inequality now yields

$$
\mathbb P\bigl\{\sigma\{M_{\lambda,3\varepsilon}>\varepsilon^\tau\}
>4m\rho\bigr\}
\le C\rho^{-A-m}\varepsilon^{m(d_\gamma-\tau)}.
$$

Use a deterministic $\varepsilon^{2/\alpha}$-net in $E$ with $O_E(\varepsilon^{-2/\alpha})$ centers belonging to $E$. The sum of these bounds over the centers and $j$ converges. Almost surely, Borel–Cantelli gives the area bound at every net point for all sufficiently large $j$. For any $\lambda\in E$ and its nearest net point $\lambda'$, [(4.2)](04-random.md#eq-rnd-continuity) gives $\|U_\lambda-U_{\lambda'}\|_\infty\le C_f\varepsilon^2\le\varepsilon$ eventually, uniformly on $E$. Hence for all $\lambda\in E$,

<a id="eq-rnd-bad"></a>

$$
\sigma\{M_{\lambda,\varepsilon}>\varepsilon^\tau\}\le4m\rho
\tag{4.7}
$$

at all sufficiently fine dyadic scales.

Fix such a realization and any $\lambda\in E$. Since $\sum_j\rho_j$ converges, there exists a positive-area set $G_\lambda$ on which $M_{\lambda,\varepsilon_j}\le\varepsilon_j^\tau$ at every scale past one common index. Restrict $\sigma$ to this set and push it forward by $U_\lambda$. To bound the mass of any ball of radius $\varepsilon_j/2$, partition the phase torus into $O(h_j^{-2})$ squares of side at most $h_j$. In each square meeting the preimage within $G_\lambda$, choose one such point. Every other point of that preimage in the same square contributes to its local mass. The ball therefore has mass at most $C h_j^{-2}\varepsilon_j^\tau$. Since $h_j^{-2}$ grows only polynomially in $j$, the mass bound holds with exponent $t$ for any $t<\tau$, after changing the constant and passing to all radii. The mass distribution principle gives $\dim_H S_\lambda\ge\tau$.

Finally take countably many $\gamma\downarrow\beta$ and $\tau\uparrow 1+1/\beta$ with $\tau<d_\gamma$. The intersection of the probability-one events still has probability one and the estimates hold there for every $\lambda\in E$. This proves Theorem [4.1](04-random.md#thm-random).

<a id="cor-rnd-measure"></a>

### Corollary 4.3 · The time distribution

In the construction of Theorem [4.1](04-random.md#thm-random) the measures $\mu_\lambda=(U_\lambda)_*\sigma$ are simultaneously exact dimensional on $E$. For each $\lambda\in E$ one has

$$
\lim_{r\downarrow0}\frac{\log\mu_\lambda(B(x,r))}{\log r}
=1+1/\beta
\quad\text{for }\mu_\lambda\text{-almost every }x .
$$

**Proof.** For $0<\gamma'<\beta$, the parallelograms used in the upper bound give $\mu_\lambda(B(x,r))\ge c_{\gamma'}r^{1+1/\gamma'}$ at every image point. For the reverse inequality in the exponent, fix any $t<\tau$ from the lower bound. Let the starting scale index in the definition of $G_\lambda$ tend to infinity. By [(4.7)](04-random.md#eq-rnd-bad) these sets increase to a set of full area. Their pushforward restrictions $\nu$ increase to $\mu_\lambda$, and each satisfies $\nu(B(x,r))\le C_\nu r^t$. The differentiation theorem for measures in Euclidean space gives $\nu(B(x,r))/\mu_\lambda(B(x,r))\to d\nu/d\mu_\lambda(x)>0$ at $\nu$-almost every $x$. Thus the lower local dimension of $\mu_\lambda$ is at least $t$ on a set of full $\mu_\lambda$-measure. Letting $\gamma'$ increase to $\beta$ and $t$ to $1+1/\beta$ through countably many choices proves the claim. ∎

<a id="cor-positive-cantor"></a>

### Corollary 4.4 · A Cantor set of dimension one third

For $\alpha=2/3$ there exists a fixed scalar input with steady trajectory closure of Hausdorff and box dimensions $11/5$ precisely on a Cantor set of irrational slopes of dimension $1/3$, and dimensions $2$ for all other irrational slopes.

**Proof.** For $j\ge1$ let $u_j$ be one at perfect squares and zero otherwise. Take

$$
E=\left\{1+\sum_{j\ge1}(u_j+4e_j)8^{-j}:
e_j\in\{0,1\}\right\}.
$$

The digit string modulo four is $(u_j)$, which is not eventually periodic. No digit is seven, so every number in $E$ is irrational. The set is a translation of the two-branch Cantor set with digits $0,4$ in base eight. At depth $j$ the $2^j$ pieces have diameter and separation comparable to $8^{-j}$ and equal Bernoulli mass $2^{-j}$. It follows that $E$ is Ahlfors $1/3$-regular. Apply Theorem [4.1](04-random.md#thm-random) with $\beta=5/6$. ∎

A larger exceptional set can also attain $5/2$ if the regularity condition on the drive is relaxed. Use the same square markers and replace $8^{-j}$ by $16^{-j}$, retaining the digits $u_j+4e_j$. The same separation and nonperiodicity argument gives an irrational Cantor set of dimension $1/4$. With $\alpha=13/24$ one has $\beta=13/24+1/8=2/3$, so Theorem [4.1](04-random.md#thm-random) gives $5/2$ on this set and two elsewhere for the phase image. This input cannot be $2/3$-Hölder by Theorem [3.1](03-bound.md#thm-direction-bound).

## 4.4 · Compact sets of prescribed packing dimension

The preceding box dimension hypothesis can be relaxed using a countable family of independent packets. This is relevant even at the endpoint $d=0$, since a compact set of packing dimension zero can have large upper box dimension.

<a id="thm-rnd-packing"></a>

### Theorem 4.5 · Realization under a packing dimension bound

Suppose $1/2<\alpha<1$, $E\subset\mathbb R$ is nonempty and compact, and

$$
\dim_{\rm P} E\le d<2(1-\alpha).
$$

There is an arbitrarily small scalar $C^{0,\alpha}$ input satisfying all conclusions of Theorem [4.1](04-random.md#thm-random) and Corollary [4.3](04-random.md#cor-rnd-measure) with $\beta=\alpha+d/2$.

**Proof.** Use the countable-cover definition of packing dimension,

$$
\dim_{\rm P} E=\inf_{E\subset\bigcup_i F_i}
\sup_i\overline{\dim}_B F_i ,
$$

where the $F_i$ are bounded. For each integer $\ell\ge1$ choose such a cover with upper box dimensions at most $d+1/\ell$. Intersect its sets with $E$, take closures and discard empty sets. These operations preserve the bound and give compact subsets of $E$. Enumerate the resulting families together as $E_j$, $j\ge1$, retaining the cover index $\ell(j)$. Sets may be repeated.

Use $P_{j,n},N_{j,n}$ given by the grid construction for $E_j$. In [(4.1)](04-random.md#eq-rnd-profile) keep the low frequencies and replace the $n$-th high frequency block by the sum of packets with $1\le j\le n$ using $P_{j,n}$, independent variables for every label $(j,n,p,k)$, and amplitudes

$$
b_{j,n}=\frac{2^{-j} Q_n^{-\alpha}}
{n\sqrt{N_{j,n}+Q_n^d}} .
$$

The bound $N_{j,n}\le C_E Q_n$ gives the uniform estimates

$$
\begin{aligned}
\sum_{j\le n} b_{j,n} N_{j,n}
&\le C_E Q_n^{1/2-\alpha}/n,\\
\sum_{j\le n} b_{j,n}^2 N_{j,n}
&\le Q_n^{-2\alpha}/n^2,\qquad
n\sum_{j\le n} b_{j,n}\le Q_n^{-\beta}.
\end{aligned}
$$

The first bound is summable in $n$. It gives uniform absolute convergence and convergence of the gradient series for each $\lambda\notin E$, since the distance from $\lambda$ to every $E_j$ is at least its distance to $E$. The second bound gives the same Hoeffding and grid estimate for the total input block. The third gives the same harmonic-sum upper bound for the response. All phase images therefore satisfy the claimed upper bound, the profile is almost surely $C^{0,\alpha}$, and the rank argument outside $E$ is unchanged.

Fix a packet index $j$ and write $\ell=\ell(j)$. At all sufficiently large $n$ the $j$-th packet is present and $N_{j,n}\le Q_n^{d+1/\ell+o(1)}$. Thus for any $\alpha+(d+1/\ell)/2<\gamma<1$ we have $b_{j,n}\ge c_{j,\gamma}Q_n^{-\gamma}$ for every $n\ge\max(2,j)$. Apply Lemma [4.2](04-random.md#lem-rnd-separated) on $E_j$ using the common low frequencies and only the $j$-th packet for the high frequency variations. Reduce the constant $c$ in the restriction $h\le c\rho^A$ so that the chosen high frequencies have $n\ge j$. All other variables can be conditioned upon, and the constants may depend on $j$. Repeating [(4.6)](04-random.md#eq-rnd-moment)–[(4.7)](04-random.md#eq-rnd-bad) gives the same lower bounds for every $\lambda\in E_j$, including the bound for lower local dimension at almost every image point. We take a countable intersection over $j$ and over sequences of exponents approaching the corresponding thresholds. For every sufficiently large $\ell$ and every $\lambda\in E$ some $E_j$ of that cover contains $\lambda$. Sending $\ell$ to infinity gives the lower bound $1+1/\beta$ simultaneously throughout $E$. ∎

<a id="cor-rnd-characterization"></a>

### Corollary 4.6 · Which compact sets attain the maximum?

Let $1/2<\alpha<1$ and let $E$ be a nonempty compact set of slopes. A scalar $C^{0,\alpha}$ profile in the stable central response model can have all three phase-image dimensions equal to $1+1/\alpha$ on $E$ and to $2$ everywhere else if and only if $\dim_{\rm P} E=0$. For compact sets consisting of irrational numbers the equivalence also holds for steady trajectory closures when the slope domain is restricted to the irrationals.

**Proof.** Sufficiency follows by taking $d=0$ in Theorem [4.5](04-random.md#thm-rnd-packing). Necessity follows from the packing bound [(3.2)](03-bound.md#eq-slope-p) for the *lower* box dimension at $b=1+1/\alpha$. The Hausdorff bound [(3.1)](03-bound.md#eq-slope-h) alone would only imply $\dim_H E=0$. ∎

---

[← Dimension bounds](03-bound.md) · [Article contents](README.md) · [Resolution and time →](05-crossover.md)
