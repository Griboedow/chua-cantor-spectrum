# 8. Which compact sets support a prescribed dimension?

[Article contents](README.md) · Section 8 of 25

Two Cantor sets can both have Hausdorff dimension zero and packing dimension one third, yet the best Hausdorff dimension guaranteed at every one of their frequencies can differ. At $\alpha=2/3$ the examples below give $11/5$ and $38/17$. The difference comes from how the free digits are distributed across scales.

Fix a nonempty compact set $E$ and $1/2<\alpha<1$. Throughout we use the [central linear response](01-system.md#eq-response) with one scalar input. Each statement about a phase image transfers to a single steady trajectory closure at an irrational slope. There are two optimization questions.

1. **A guarantee everywhere.** How large can we make the infimum of the Hausdorff dimension over $E$, keeping the dimension two off $E$? [Theorem 8.2](#thm-profile-sharp) gives an attained formula via dyadic covers. It also optimizes the lower box dimension.
2. **Identical dimensions everywhere.** Which values can we impose simultaneously in all three senses at every point of $E$? [Theorem 8.3](#thm-exact) gives an exact, infinite variational formula for this stronger problem. Under the local counting condition (8.4) the simpler formula already gives an attaining input.

A high lower bound by itself does not rule out an even higher upper box dimension along selected scales. The [binary example](#two-compact-sets) exhibits this distinction.

## 8.1 · A sharper upper bound

Fix $1/2<\alpha<1$ and put $s=2(1-\alpha)$. For a nonempty bounded set $F$ of slopes, let

$$
C_n(F)=\min_{\mathcal I}\sum_{I\in\mathcal I}2^{s(n-m_I)},
\qquad
d_s(E)=\inf_{E=\bigcup_j F_j}\ \sup_j\limsup_{n\to\infty}
\frac{\log_2 C_n(F_j)}{n}.
$$

Here $\mathcal I$ covers $F$ by half-open dyadic intervals $I=[k2^{-m_I},(k+1)2^{-m_I})$ at levels $0\le m_I\le n$. In $d_s$ the covers are countable and their members are nonempty subsets of $E$. One can pay one unit per occupied level-$n$ cell or buy a larger interval covering many such cells at a discount. In particular $0\le d_s(E)\le\min(s,\dim_{\rm P}E)$, by the level-zero and level-$n$ covers and the countable-cover definition of packing dimension.

For context, this dyadic cost has the same exponential growth as the kernel capacities in [Falconer's work on dimension profiles](https://doi.org/10.4171/JFG/96). To see this directly, take the reciprocal of the infimum over probabilities carried by $F$ of the integral of $\min(1,(2^n|x-y|)^{-s})$ against two independent draws, with value one on the diagonal. Inside each member of a disjoint minimizing cover the kernel is at least the reciprocal of that member's cost. Cauchy–Schwarz gives energy at least $1/C_n$. Conversely the tree measure constructed just below, using $C_n$ for normalization, gives energy $O((n+1)/C_n)$ by splitting into dyadic distance shells. For general nonmeasurable pieces take finite-support probabilities. [The finite implementation](../src/profile.py) returns an enclosing interval, a cover and a mass certificate.

<a id="thm-profile-upper"></a>

### Theorem 8.1 · Upper bound from mixed scales

Let $E$ be nonempty and bounded. For one fixed scalar $C^\alpha$ input in the central response model, if $\underline{\dim}_{\rm B}S_\lambda\ge b>2$ everywhere on $E$, then

$$
b\le 1+\frac{1}{\alpha+d_s(E)/2}.
\tag{8.1}
$$

**Proof.** The case $d_s(E)=0$ is [the flow rectangle bound](01-system.md). Otherwise fix $0<h<d_s(E)$ and $2<a<b$. Cover $E$ by the increasing sets on which

$$
N_{2\varepsilon}(S_\lambda)\ge\varepsilon^{-a}
\quad\text{for all }0<\varepsilon<1/j
$$

for successive integers $j$. For some nonempty member $F$ of this cover, $C_n(F)\ge M^h$ infinitely often, with $M=2^n$. Fix any such $n$.

There is a probability $\nu$ supported on finitely many slopes of $F$ with

<a id="eq-profile-mass"></a>

$$
\nu(J)\le C M^{-h}\max(1,(M/L)^s)
\tag{8.2}
$$

for every interval $J$ of length at most $2/L$, $L\ge1$. Indeed the optimal cost in an occupied level-$m$ cell is the smaller of $2^{s(n-m)}$ and the sum of its children's optimal costs, with occupied leaves costing one and empty cells zero. Send each root's optimal cost down the tree, splitting mass so that each child receives at most its optimal cost. At each occupied leaf put its received mass at one point of $F$ there. Divide by the total $C_n(F)$. At most four cells of length $2^{-m}$ are needed for $J$ when $m=\min(n,\lfloor\log_2 L\rfloor)$. This proves [(8.2)](#eq-profile-mass).

Use the transverse bands $A_L$ from [Section 3](03-bound.md#eq-band-cost), with dyadic $L\ge1$. For a single Fourier mode $(u,v)$ in the band $L/2<|v|\le L$, each unit interval of $u+\lambda v$ corresponds to a slope interval of length at most $2/L$. Summing the squared resolvent bound against [(8.2)](#eq-profile-mass) over these unit intervals, then using the input energy bound from Section 3, gives

$$
\int A_L(\lambda)\,d\nu(\lambda)
\le C M^{-h} L^{-2\alpha}\max(1,(M/L)^s).
\tag{8.3}
$$

Write $Z(t,r)=U_\lambda(t,r+\lambda t)$ on $[0,2\pi]^2$ and let $P_L(t,\cdot)$ be its $L$-band in $r$. Write $\mathbb E$ for the average over $\nu$ and normalized time $t\in[0,2\pi]$. Parseval and the shear give $\mathbb E\|P_L\|_2^2=\int A_L\,d\nu$, where the norm is in $r$. Split $Z=P+R$ at $M$ with the zero band in $P$. By Cauchy–Schwarz and orthogonality the length of the low-frequency path satisfies

$$
\mathbb E\,{\rm length}(P)\le
 C\left(\sum_{L\le M}L^2\int A_L\,d\nu\right)^{1/2}
 \le C\sqrt{n+1}\,M^{1-\alpha-h/2}.
$$

Each dyadic term inside the square root costs at most $C M^{s-h}$ since $s=2-2\alpha$.

For a continuous path $g$ on the transverse interval let $V_2(g)$ denote the supremum of $(\sum_i|g(b_i)-g(a_i)|^2)^{1/2}$ over finite families of subintervals with disjoint interiors. For a trigonometric polynomial $Q$ of degree at most $L$,

$$
V_2(Q)^2\le C L\|Q\|_2^2.
$$

On intervals of length at most $1/L$ the sum of squared increments is bounded by $L^{-1}\int|Q'|^2$ by Cauchy–Schwarz. The left endpoints of the longer intervals are $1/L$-separated, and so are the right endpoints. Around each endpoint $x$ use an interval $J_x$ of length $1/L$ and periodic extension. Averaging the fundamental theorem of calculus gives $|Q(x)|^2\le 2L\int_{J_x}|Q|^2+2L^{-1}\int_{J_x}|Q'|^2$. The intervals centered on each separated family have bounded overlap, and $\|Q'\|_2\le L\|Q\|_2$ by Parseval. This proves the estimate.

Consequently, by the triangle inequality in variation and in $L^2$,

$$
\bigl(\mathbb E V_2(R)^2\bigr)^{1/2}
\le C\sum_{L>M}\left(L\int A_L\,d\nu\right)^{1/2}
\le C M^{(1-2\alpha-h)/2}.
$$

The series is geometric because $\alpha>1/2$. This argument applies to the actual high-frequency path. Indeed $\|P_L\|_\infty\le C\sqrt{L}\|P_L\|_2$ by Cauchy–Schwarz on the coefficients, so the same series gives uniform convergence in $r$ for almost every $(\lambda,t)$. Its limit plus $P$ equals $Z$ by Fourier uniqueness and continuity.

Cover a transverse path by starting a new ball whenever the displacement from the last center reaches $\varepsilon$. Each completed displacement uses either at least $\varepsilon/2$ of the low path length or a high path increment of size at least $\varepsilon/2$. Thus the number of balls needed is at most

$$
1+2\varepsilon^{-1}{\rm length}(P)
+4\varepsilon^{-2}V_2(R)^2 .
$$

At $\varepsilon=M^{-(\alpha+h/2)}$ the average of this expression is at most $C\sqrt{n+1}\,M$. For each slope separately partition time into strips of comparable length $c\varepsilon$ with $c$ small enough that the displacement in time is at most $\varepsilon$ across a strip. This is possible uniformly by the response equation. Choose a transverse slice in each strip on which the expression is at most twice its strip average and enlarge the covering balls to radius $2\varepsilon$. Integration over slopes now yields, for large $n$ in the chosen sequence,

$$
\varepsilon^{-a}\le\int N_{2\varepsilon}(S_\lambda)\,d\nu(\lambda)
\le C\sqrt{n+1}\,M\varepsilon^{-1}.
$$

Taking logarithms and sending $n$ to infinity gives $(a-1)(\alpha+h/2)\le1$. Let $a\uparrow b$ and $h\uparrow d_s(E)$. ∎

### An optimal bound in terms of packing dimension alone

If $p=\dim_{\rm P}E$, then

$$
\frac{sp}{s+(1-s)p}\le d_s(E)\le\min(p,s).
$$

For the lower bound fix $0<t<p$. In any countable cover one member has at least $2^{tm}$ occupied level-$m$ cells for infinitely many $m$. Take $n=\lceil(1-t+t/s)m\rceil$. A cover cell at level $k\le(1-t)m$ already costs at least $2^{tm}$. For $(1-t)m<k\le m$ its cost is at least $2^{m-k}$, the number of its level-$m$ descendants. For $k>m$ it costs at least one and can meet just one level-$m$ cell. Hence $C_n\ge2^{tm}$ for that member. Let $t\uparrow p$. The case $p=0$ is immediate. The dense blocks at the end of Section 8.3 attain the lower bound. In particular at $\alpha=2/3$, $p=1/3$ the universal guarantee cannot exceed $38/17$, even if the Hausdorff dimension of $E$ vanishes.

## 8.2 · Exact answers for irregular sets

Suppose $E$ can be covered by countably many bounded pieces $G$ satisfying the following local counting condition. For every $\eta>0$ there is $C_{\eta,G}$ such that inside any level-$m$ interval the number of level-$n$ cells meeting $G$ is at most

$$
C_{\eta,G}\,2^{\eta n}\,2^{s(n-m)}
\quad(0\le m\le n).
\tag{8.4}
$$

It suffices that each piece have quasi-Assouad dimension at most $s$. In the usual local covering definition, for every $\delta,\rho>0$ one has the bound $C_{\delta,\rho}(R/r)^{s+\rho}$ on the number of radius-$r$ balls needed inside a radius-$R$ ball for $0<r\le R^{1+\delta}\le R\le1$. Take $R=2^{-m},r=2^{-n}$ and $\delta,\rho<\eta$. In the range $n\ge(1+\delta)m$ this yields (8.4) up to constants, since each ball meets a bounded number of grid cells. For $n<(1+\delta)m$ simply count all $2^{n-m}\le2^{\delta n}$ descendants.

For any $F\subset G$, summing (8.4) over a minimizing cover of $F$ bounds its occupied level-$n$ count by $C_{\eta,G}2^{\eta n}C_n(F)$. Thus $\overline{\dim}_{\rm B}F=\limsup_n n^{-1}\log_2 C_n(F)$. Intersecting arbitrary covers of $E$ with the countably many $G$ proves $d_s(E)=\dim_{\rm P}E$.

For a nonempty compact $E$ under (8.4), with $p=\dim_{\rm P}E<s$, Theorem 8.1 and [Theorem 4.5](04-random.md#thm-rnd-packing) now give the sharp common value

$$
D_{\max}=1+\frac1{\alpha+p/2}.
$$

It is attained in Hausdorff and both box dimensions, with dimension two off $E$. At $p=s$ the maximum is two. A smooth input proportional to $\cos a+\cos(2a)+\cos b$ attains two everywhere by the rank calculation in [Section 4](04-random.md#eq-rnd-v).

### A Cantor set with Hausdorff dimension zero and packing dimension one third

Take $\alpha=2/3$, $n_j=2^{2^j}$ for $j\ge0$, and $A=\bigcup_{k\ge0}(n_{2k},n_{2k+1}]\cap\mathbb N$. With $u_i$ the indicator of perfect squares, use

$$
E=\left\{1+\sum_{i\ge1}(u_i+4e_i)8^{-i}:
e_i\in\{0,1\},\quad e_i=0\text{ for }i\notin A\right\}.
$$

The square markers rule out rational numbers as in [Corollary 4.4](04-random.md#cor-positive-cantor). At depth $n$ the $2^{|A\cap[1,n]|}$ cylinders have diameter at most $8^{-n}$ and separation at least $3\cdot8^{-n}$. The free-position proportion tends to zero along $n_{2k}$ and one along $n_{2k+1}$. These covers give Hausdorff dimension zero and upper box dimension $1/3$. Every nonempty cylinder has the same upper box dimension, since fixing a finite prefix does not change the limiting proportions. In a countable cover by subsets of $E$ at least one relative closure contains a cylinder by the Baire category theorem. Closure preserves upper box dimension, proving packing dimension $1/3$. Inside a ball of radius $8^{-m}$ only a bounded number of depth-$m$ cylinders occur, each with at most $2^{n-m}$ descendants of depth $n$. Rounding scales to powers of eight gives the local counting bound with exponent $1/3$, more than enough for (8.4). The exact common maximum here is $11/5$. This example does not identify all sets with these two dimensions.

## 8.3 · Optimal guarantees and two different Cantor sets

<a id="thm-profile-sharp"></a>

### Theorem 8.2 · Attaining the bound simultaneously

Write $B(z)=1+1/(\alpha+z/2)$ for $0\le z\le s$. Over all single profiles with dimension two off $E$,

$$
\max_f\inf_{\lambda\in E}\dim_{\rm H}S_\lambda
=\max_f\inf_{\lambda\in E}\underline{\dim}_{\rm B}S_\lambda
=B(d_s(E)).
$$

One input attains both maxima. If $d_s(E)=s$, this reads two. All dimensions off $E$ in this statement are for phase images.

**Proof.** The upper bounds are Theorem 8.1 and the inequality between Hausdorff and lower box dimensions.

Write $d=d_s(E)$ and $\beta=\alpha+d/2$. We construct one profile for which every $\lambda\in E$ satisfies $\dim_{\rm H} S_\lambda\ge 1+1/\beta$, while at every $\lambda\notin E$ the map is $C^1$ with a rank-two patch. If $d=s$, the target is two. The smooth input $\cos b+\cos a+\cos(2a)$ already works at every slope by the rank calculation below. Assume henceforth that $d<s$.

### Packets selected by interval covers

Choose $\delta_\ell\downarrow d$ with $d<\delta_\ell\le\delta_1<s$. For each $\ell$ take a countable cover of $E$ by nonempty compact subsets whose individual $\limsup_n n^{-1}\log_2 C_n$ are strictly below $\delta_\ell$. Indeed, intersect each member of a qualifying cover with $E$ and take closures. Replacing each interval by itself and the two neighbors at the same level covers the closure at a cost factor of at most three, since each fixed-scale cover is finite. Enumerate these covers together as $F_j$, retaining the corresponding $d_j=\delta_{\ell(j)}$ and $\beta_j=\alpha+d_j/2$. Repetitions are allowed.

For each $j$ and all $n\ge n_j\ge j$, take a dyadic cover of $F_j$ at cost at most $2^{d_j n}$. Discard intervals missing $F_j$. A selected level-$m$ cell $[h2^{-m},(h+1)2^{-m})$ has cost $2^{s(n-m)}$. Consequently its level and the number $N_{j,n,m}$ of selected cells at that level satisfy

$$
(1-d_j/s)n\le m\le n,
\qquad N_{j,n,m}\le 2^{d_j n-s(n-m)} .
$$

Increase $n_j$ so every selected $m$ is at least two. Write $P_{j,n,m}$ for the corresponding integers $p=-h$. In [(4.1)](04-random.md#eq-rnd-profile) retain $\cos b$ and the low random modes. Replace the whole high-frequency sum by the sum over $j,n,m$ above of

$$
a_{j,n,m}\operatorname{Re}
\sum_{p\in P_{j,n,m}}\sum_{k=1}^{m}2^{-k} Z_{j,n,m,p,k}
\exp\!\big(i((p+k)a+2^m b)\big),
\qquad
a_{j,n,m}=2^{-j}n^{-2}2^{-m+(1-\beta_j)n}.
$$

All random variables are independent with the same laws as in Section [4](04-random.md), including for coincident frequencies. The cost bound gives

$$
N_{j,n,m}a_{j,n,m}^2
\le 2^{-2j}n^{-4}2^{-2\alpha m},
\qquad
N_{j,n,m}a_{j,n,m}
\le C_E 2^{-j}n^{-2}2^{-(\alpha-1/2)m},
$$

where the second inequality uses $N_{j,n,m}\le C_E2^m$. Thus the forcing converges absolutely for all realizations. At fixed $m$ the sum of squared bounds of the centered independent summands at any point is at most $C m^{-3}2^{-2\alpha m}$, since $n\ge m$. The degree in each angle is $O_E(2^m)$. As in Section [4.1](04-random.md), Hoeffding's inequality and Bernstein's grid argument give a probability at most $C_E 2^{2m}\exp(-c m^3)$ that the supremum of this block exceeds $2^{-\alpha m}$. Borel–Cantelli and dyadic summation give $f\in C^{0,\alpha}$ almost surely. We work with the linear convolution and rescale the final chosen input by a sufficiently small positive constant just once.

If $\lambda\notin E$, the selected cells meet $E$, so eventually $|p+k+2^m\lambda|\ge 2^{m-1}\operatorname{dist}(\lambda,E)$ for all the high modes. The resolvent decay in [(4.3)](04-random.md#eq-rnd-v) offsets the phase derivative factor $O_E(2^m)$. Absolute convergence of the derivative series gives $C^1$. Choose $l\in\{1,2\}$ different from $\lambda$. All high vertical frequencies are divisible by four. Thus only $(l,0)$ and $(0,1)$ contribute to the Fourier coefficient of $\partial_a U_\lambda\times\partial_b U_\lambda$ at $(l,1)$. Their contribution is a nonzero multiple of $v(l)\times v(\lambda)$ whenever the two low random coefficients are nonzero, a single probability-one condition for all such slopes. The same calculation works for the smooth input at $d=s$. This proves dimension two off $E$.

### Why coarser cells still separate nearby phase points

Fix $j$ and $\beta_j<\gamma<1$. We prove the joint estimate [(4.4)](04-random.md#eq-rnd-joint) uniformly over $F_j$. Denote the number of phase pairs by $M$, their first-angle separation by $\rho$, and the allowed diameter of each pair by $H\le c\rho^A$. Use $u$ for a signed first-angle difference within one pair and $r$ for its signed second-angle difference minus $\lambda u$. The normalization for this pair is $t=\max(|u|,|r|^\gamma)$. The low-family argument of Lemma [4.2](04-random.md#lem-rnd-separated) applies unchanged when $|u|\ge |r|^\gamma$.

Otherwise take $1\le 2^n|r|<2$. By decreasing $c$, ensure $n\ge n_j$ and $(1-d_j/s)n\ge 6M$. Choose a cell of the cover at $j,n$ containing $\lambda$, with level $m$ and label $p$. Then $q=2^m$, $\xi=p+q\lambda\in[0,1)$, and the phase difference of the two carriers is $qr+\xi u$ modulo $2\pi$. Its first term has absolute value between $2^{m-n}$ and $2^{m-n+1}\le 2$, while

$$
\frac{|u|}{2^{m-n}}
\le C 2^{-(\gamma-d_j/s)n}
\le C_E' H^{\gamma-d_j/s}.
$$

The exponent is positive since $\beta_j-d_j/s=\alpha(1-d_j/s)>0$. Thus the difference of the two complex unit carriers has modulus at least $c_0 2^{m-n}$. Although it may be small, its product with the packet amplitude satisfies

$$
c_0 a_{j,n,m}2^{m-n}
=c_0 2^{-j}n^{-2}2^{-\beta_j n}
\ge c_{j,\gamma}|r|^\gamma .
$$

In the high-family polynomial interpolation of Lemma [4.2](04-random.md#lem-rnd-separated), the error in replacing the second jet by the first is $O_M(|u|)$, since those jets depend only on the first angle and their coefficients and degrees are bounded in terms of $M$. After dividing by the carrier difference this error is $O_{M,E}(H^{\gamma-d_j/s})$. Choose $A$ large and $c$ small to absorb it against the polynomial inverse bound in $1/\rho$ from that lemma. The triangular matrix $T_\xi$ and its inverse are uniformly bounded on $[0,1]$. The amplitude estimate above therefore gives the same right-inverse bound for differences divided by $t$. The zeros at the other endpoints, conditioning on all unselected variables, and the minor estimate in Lemma [4.2](04-random.md#lem-rnd-separated) are unchanged, even if labels are reused. This proves [(4.4)](04-random.md#eq-rnd-joint) with constants depending on $j,M,\gamma$.

The proof from [(4.5)](04-random.md#eq-rnd-integral) through [(4.7)](04-random.md#eq-rnd-bad) now applies to $F_j$. In particular, [(4.2)](04-random.md#eq-rnd-continuity) holds for the entire input, so the passage from deterministic nets to every slope in $F_j$ is valid. Taking countably many $\gamma\downarrow\beta_j$ and lower exponents approaching $1+1/\beta_j$ gives $\dim_{\rm H}S_\lambda\ge 1+1/\beta_j$ simultaneously on $F_j$ almost surely. Intersect these events over $j$. For any $\lambda\in E$ there is a covering member through $\lambda$ for every $\ell$. Sending $\delta_\ell$ to $d$ gives the asserted lower bound throughout $E$. ∎

### The upper box dimension at selected scales

Write $B(z)=1+1/(\alpha+z/2)$ for $0\le z\le s$. The upper box dimension has a different sharp bound whenever the exceptional set is especially small in Hausdorff dimension. We first give a single-scale version of the argument that will also apply to digit sets.

### A finite-scale estimate

Use the independent low family of [(4.1)](04-random.md#eq-rnd-profile), and high packets of the same form as above, with an almost surely $C^\alpha$ total input. For each integer $n$ allow polynomially many deterministic tests. A test specifies a bounded set $F$ of slopes in a common fixed compact interval, and a number $2^{-C n}\le w\le 1$. For every $\lambda\in F$ and every $2\le m\le n$, require a packet with $q=2^m$, $|p+q\lambda|\le 1$, at least the first $m$ independent labels $k$ with weights $2^{-k}$, and amplitude at least $w2^{-\alpha m}$. Other independent packets are unrestricted. Put $\varepsilon=w2^{-\alpha n}$. Almost surely, for each fixed $\eta>0$, all sufficiently large $n$, every test and every $\lambda\in F$ satisfy

$$
N_{\varepsilon/2}(S_\lambda)
\ge c_\eta n^{-C_\eta}\varepsilon^{-1}2^{(1-\eta)n}.
$$

We use the linear convolution before final rescaling. Fix a moment order $M$ and impose the conditions of Lemma [4.2](04-random.md#lem-rnd-separated) with $M$ pairs, $\rho=(1+n)^{-2}$ and pair diameter $H=c\rho^A$. In place of the normalization there, use

$$
T=\max\left(|u|,\ w|r|^\alpha\mathbf 1_{\{|r|\ge2^{-n}\}}\right),
$$

with $u$ the first-angle difference and $r$ the transverse difference. If the second term dominates, choose $m\le n$ with $1\le 2^m|r|<2$. The pair diameter condition ensures $m\ge 6M$ for large $n$. The carrier difference is bounded below since $|p+2^m\lambda|\le1$, and the amplitude is at least $2^{-\alpha}T$. The proof of the lemma therefore gives the joint bound with factors $\min(1,(3\varepsilon/T)^3)$, interpreted as one at $T=0$. All constants are uniform in the tests. Integrating a single factor in $(u,r)$ costs at most

$$
C\varepsilon 2^{-n}
+C\varepsilon^3 w^{-2}\int_{2^{-n}}^\infty x^{-2\alpha}\,dx
\le C_\alpha\varepsilon 2^{-n}.
$$

Indeed the integral in $u$ is $O(\varepsilon)$ when $|r|<2^{-n}$ and at most $C\varepsilon^3/(w|r|^\alpha)^2$ otherwise. This is where $2\alpha>1$ matters.

In [(4.6)](04-random.md#eq-rnd-moment) the right-hand side is thus at most $C\rho^{-A}(\varepsilon 2^{-n})^M$. Repeating the separated-choice and Markov argument at mass threshold $\varepsilon 2^{-(1-\eta)n}$ bounds the failure probability at a given slope by $C\rho^{-A-M}2^{-\eta M n}$. The deterministic $\varepsilon^{2/\alpha}$-nets in the tested sets have cardinalities at most $C'2^{2(C+\alpha)n/\alpha}$. Choose $M$ so that $\eta M>2(C+\alpha)/\alpha$. Summing over the nets and the polynomially many tests is then finite. Borel–Cantelli and [(4.2)](04-random.md#eq-rnd-continuity) yield the analog of [(4.7)](04-random.md#eq-rnd-bad) at this threshold simultaneously for all tested slopes. At least half the phase area has local mass at most that threshold. Partitioning into $O(H^{-2})$ squares as in Section [4](04-random.md#eq-rnd-bad), each ball of radius $\varepsilon/2$ covers at most $C H^{-2}\varepsilon 2^{-(1-\eta)n}$ of this area. This proves the claimed covering bound. We may take a countable sequence $\eta\downarrow0$.

### Maximizing the three infima together

Let $h=\dim_{\rm H} E$. For $d_s(E)<s$, one input attains three sharp values simultaneously.

$$
\inf_{\lambda\in E}\dim_{\rm H}S_\lambda
=\inf_{\lambda\in E}\underline{\dim}_{\rm B}S_\lambda
=B(d_s(E)),\qquad
\inf_{\lambda\in E}\overline{\dim}_{\rm B}S_\lambda=B(h).
$$

Here $h\le d_s(E)$ when $d_s(E)<s$. To see this, on each piece with $C_n(F)\le 2^{d'n}$ eventually, $d'<s$, each interval in an optimal cover has length at most $2^{-(1-d'/s)n}$ and the sum of the $d'$-powers of lengths is at most $2^{-d'n} C_n(F)\le1$. Use countable stability and $d'\downarrow d_s(E)$. The upper bounds on the infima follow from Theorem 8.1 and [(3.1)](03-bound.md#eq-slope-h).

Keep the preceding construction and add independent labels as follows. Choose $h_j\downarrow h$ with $h<h_j<s$. Take a dyadic Hausdorff cover of $E$ by occupied cells of levels $n\ge\max(2,j^2)$ with $\sum 2^{-h_j n}\le 1$. Such covers follow by replacing each interval of a sufficiently fine ordinary cover by a bounded number of comparable dyadic cells. At each represented $n$ take the ancestors of these level-$n$ cells at every level $2\le m\le n$, including the cells themselves. There are at most $2^{h_j n}$ distinct ancestors at each $m$. Use one packet for every such ancestor, with slope label $p$ as above, $q=2^m$, and amplitude

$$
w_{j,n}2^{-\alpha m},\qquad w_{j,n}=2^{-j}n^{-2}2^{-h_j n/2}.
$$

At fixed $j,n,m$ the number of packets times their squared amplitude is at most $2^{-2j}n^{-4}2^{-2\alpha m}$. At each fixed $m$ the countable sums are absolutely convergent polynomials of bounded degree, and the same Hoeffding estimate follows by finite truncation. The absolute convergence, Hölder regularity and rank calculation off $E$ are unchanged. Conditioning on the added labels leaves the earlier lower bound valid. For the upper box lower bound, test the portion of $E$ covered at each $j,n$ with $w=w_{j,n}$. Every $\lambda\in E$ belongs to at least one test for every $j$, and $j/n\to0$ along these choices. Hence $-\log_2\varepsilon=(\alpha+h/2+o(1))n$ along them. The finite-scale estimate gives $\overline{\dim}_{\rm B} S_\lambda\ge B(h)$ everywhere on $E$, as claimed.

For $d_s(E)=s$ the first two maxima are two. If also $h\ge s$, (3.1) shows that the third is two as well. If $h<s$, keep the extra Hausdorff-cover packets just described and use the two low families with vertical indices zero and four from [Theorem 9.1](09-spectrum.md#thm-spectrum), together with $\cos b$. The baseline argument of that theorem gives Hausdorff dimension at least two at every slope, conditional on the high modes. Off $E$ the response is $C^1$ as before. The finite-scale estimate still applies, since the low family of vertical index zero is present. Thus the third maximum in general equals $B(\min(h,s))$.

### Exact values for digit sets with long dense blocks

Here we can say more than a bound on infima. Let $E$ be a set of binary expansions in $[1,2)$ with prescribed digits at some positions and completely free digits at the others. Require infinitely many prescribed zeros and ones, and let $k_m$ count the free digits through position $m$, with $k_0=0$. Write

$$
c_n=\min_{0\le m\le n}(k_m+s(n-m)),\qquad
d=\limsup_n c_n/n<s,\qquad h=\liminf_m k_m/m.
$$

Then $\dim_{\rm H}E=h$, $\dim_{\rm P}E=\limsup_m k_m/m$ and $d_s(E)=d$. Indeed, the fair independent digits give mass $2^{-k_m}$ to every occupied level-$m$ cell. The Hausdorff formula follows by the level covers and the mass distribution principle, since an interval of length $2^{-m}$ meets at most three such cells. The mass bound shows $C_n(E)\ge 2^{c_n}$ by summing over any cover. Choosing an entire level attaining the minimum proves equality. Every relative cylinder has the same limiting exponents because prescribing a finite prefix changes the free counts by a bounded amount. In any countable cover one relative closure contains a cylinder by Baire's theorem. Closure preserves upper box dimension and changes $C_n$ by at most a factor three. This proves the two countable-cover formulas.

One profile realizes, at **every** $\lambda\in E$,

$$
\dim_{\rm H} S_\lambda=\underline{\dim}_{\rm B}S_\lambda=B(d),
\qquad
\overline{\dim}_{\rm B}S_\lambda=B(h).
$$

Use the same low modes and one independent packet per occupied level-$m$ cell at each $m\ge2$, with amplitude $a_m=m^{-2}2^{-\alpha m-k_m/2}$. The convergence and regularity estimates are as before since $2^{k_m}a_m^2=m^{-4}2^{-2\alpha m}$. Off $E$ the phase image again has dimension two.

For the Hausdorff lower bound at transverse differences $1\le 2^n|r|<2$, take the cell through $\lambda$ at a level $m$ minimizing $c_n$. For every fixed $d<d'<s$ and all large $n$, $m\ge(1-d'/s)n$ and

$$
2^{m-n}a_m=m^{-2}2^{-\alpha n-c_n/2}
\ge n^{-2}2^{-(\alpha+d'/2)n}.
$$

Thus the coarser-cell interpolation and moment argument applies for every $\gamma>\alpha+d'/2$ below one. Let $d'\downarrow d$. For the reverse bound, the harmonic sum in [Section 4](04-random.md#eq-rnd-v) bounds each response block by $C m a_m$, uniformly in the slope. Bernstein's inequality in the second coordinate bounds the transverse derivative of the sum through $n$ by

$$
C+C\sum_{m=2}^n m 2^m a_m
\le C(1+n)2^{(1-\alpha)n-c_n/2}.
$$

The tail is bounded by $C 2^{-\alpha n-k_n/2}\le C 2^{-\alpha n-c_n/2}$ by monotonicity of $k_n$. Thus a transverse interval of length $2^{-n}$ has image diameter at most $C(1+n)2^{-\alpha n-c_n/2}$. Use this last bound as the longitudinal step too, invoking the bounded flow derivative. Since $0\le c_{n+1}-c_n\le s$, these radii eventually decrease to zero with bounded successive ratios. The resulting cover gives lower box dimension at most $B(d)$ along $c_n/n\to d$, and upper box dimension at most $B(h)$ since $\liminf c_n/n=h$. For the latter identity use $c_n\le k_n$ and $k_m\ge (h-\delta)m-O_\delta(1)$ for every $\delta>0$, with $h\le d<s$.

Finally at each $n$ test all of $E$ with $w=n^{-2}2^{-k_n/2}$. All required amplitudes are present by monotonicity of $k_m$. Along $k_n/n\to h$ the finite-scale estimate proves the matching upper box lower bound. ∎

<a id="two-compact-sets"></a>

### Two Cantor sets with the same Hausdorff and packing dimensions

For $\alpha=2/3$, take integers $L_1=8$, $L_{j+1}=L_j^2$. Make the binary positions $2L_j<i\le 3L_j$ free except for perfect squares. Prescribe a one at every square and a zero at every remaining fixed position. Infinitely many prescribed ones and unbounded runs of prescribed zeros preclude eventual periodicity. This is an irrational Cantor set. For $2L_j\le n\le 2L_{j+1}$ we have, uniformly,

$$
k_n=\min(n-2L_j,L_j)+o(L_j),\qquad
c_n=\min(s(n-2L_j),L_j)+o(L_j).
$$

Indeed earlier blocks contribute $o(L_j)$ digits and only $O(\sqrt{L_j})$ squares are lost in the current block. For the minimum defining $c_n$, levels before $2L_j$ cost at least $s(n-2L_j)$, while within the active block the idealized cost increases with $m$ and after it the cost decreases. This proves the formulas. The free proportion has liminf zero and limsup $1/3$. The profile ratio peaks asymptotically at $n=(2+1/s)L_j+O(1)$, yielding $d=1/(2+1/s)=2/7$. Thus one input gives at every exceptional slope

$$
\dim_{\rm H} S_\lambda=\underline{\dim}_{\rm B} S_\lambda=38/17,
\qquad \overline{\dim}_{\rm B} S_\lambda=5/2 .
$$

In contrast the sparse base-eight example with the same two set dimensions has sharp common Hausdorff lower bound $11/5$. Hence even for the common Hausdorff objective the two ordinary dimensions of $E$ alone do not determine the answer.

More generally, for $0<p<1$ take free blocks $\lfloor(1-p)L_j\rfloor<i\le L_j$ with the same square markers, discarding finitely many initial blocks if necessary. The previous calculation replaces $2L_j$ by $\lfloor(1-p)L_j\rfloor$ and the block length by $pL_j+O(1)$. Now the packing dimension is $p$ and the profile is $p/(1-p+p/s)$. This proves sharpness of the packing-only bound for the guaranteed Hausdorff and lower box dimensions. The endpoints $p=0,1$ follow from the two bounds coinciding there.

## 8.4 · Exact equality on arbitrary compact sets

The mixed-scale formula answers a maximin question. Sometimes the experiment requires something stronger. Can we impose **the very same value** of Hausdorff and both box dimensions at every selected slope, as well as two on the complement? Here is an exact alternative formula for that question. It is variational and much more expensive. It uses finite tables independent of the requested set, followed by countable covers of slope sets. It also tests whether a chosen endpoint is attained.

Let $X=\mathbb R$ for phase images. To prescribe only irrational trajectory closures use $X=\mathbb R\setminus\mathbb Q$. Let $E\subset X$ be nonempty and compact and define $E_1=E$, $E_0=X\setminus E$. Fix $D_*=1+1/\alpha$. Write $\mathcal B_\alpha(E;X)$ for the set of numbers $b\in[2,D_*]$ attainable in all three dimensions throughout $E_1$, with all three dimensions two on $E_0$, using one scalar input in the central model.

### Finite tables independent of the prescription

At stage $N\ge1$ put $M=2^{8N}$. Split $[-N,N]$ into slope cells of length $1/M$ using left endpoints $\lambda_i$, including the final right endpoint in the last cell. Use the $M$ by $M$ phase grid $P$ of multiples of $2\pi/M$ in both coordinates. Distances $d$ on this grid are maximum circular distances in **turns**. All of the following matrices depend only on $N,\alpha$ and the fixed circuit.

1. Form a matrix $A$ with columns indexed by $P$ and rows by slope cell $i$, grid phase $a$ and state coordinate. At each time $t=l/M$, $0\le l<80NM$, add the three entries of $e^{Bt}e_3/M$ to the corresponding rows in the column nearest to $a-t(1,\lambda_i)$ on the phase torus. Round each contribution to within $M^{-2}$ by rational numbers. Resolve grid ties in coordinate order. The zero-time grid locations are exact, and a nonzero rational displacement cannot be an odd half-grid step in radians.
2. Form a matrix $G$ with rows $\pm e_a^{\mathsf T}$ and $e_a^{\mathsf T}-e_{a'}^{\mathsf T}$ for all ordered pairs of distinct grid points. The respective entries of the column $g$ are one and $M^{-1}\lceil M d(a,a')^\alpha\rceil$.
3. List the arrays $z$ with one entry per row of $A$, on the lattice $M^{-1}\mathbb Z\cap[-64,64]$. Retain exactly those satisfying the following compatibility inequalities,

<a id="eq-compatible"></a>

$$
w^{\mathsf T}z\ \le\ g^{\mathsf T}v+2^{-N}\|w\|_1
\qquad (G^{\mathsf T}v=A^{\mathsf T}w,\ v\ge0).
\tag{8.5}
$$

This is a finite test. In each orthant for $w$, intersect the constraints with $\|w\|_1+\sum v_i=1$ and check the vertices of the resulting bounded polytope. The zero vector contributes nothing. For rational $\alpha$, the compatibility test (8.5) can use rational arithmetic, computing the rounded costs by integer powers. Rational enclosures for the weights follow from the matrix exponential series with its scalar exponential remainder bound. Any fixed choice within the stated rounding error works.

Read a surviving array at slope cell $i$ as a finite cloud $Z_i$ of state triples, one per grid phase. Record two statistics for each $1\le k\le N$.

- $B_k(Z)$ counts occupied half-open dyadic cubes of side $2^{-k}$ in $\mathbb R^3$.
- $H_k(Z,u)$ is the cheapest cover of the cloud by dyadic cubes of levels $0,\ldots,k$ with a level-$l$ cube costing $2^{-lu}$. Compute it by the same child-or-parent minimum as in Section 8.1, with eight children.

Store the joint rows across **all** slope cells. Choosing separate rows at different slopes would discard the single-input constraint.

### A formula involving only covers and the tables

A choice $\mathcal F$ consists, for each $z'=0,1$ and integer $j\ge1$, of a countable cover

$$
E_{z'}=\bigcup_{i\ge1} F_{z'ji}
$$

by bounded subsets, allowing empty entries. Each stage needs only the Boolean information of which slope cells meet the first finitely many sets. At a proposed level $b$ put $t_0=2$, $t_1=b$. In a single surviving array require, for $z'\in\{0,1\}$, $i,j,k\le N$ and **every** slope cell $I$ meeting $F_{z'ji}$,

<a id="eq-incidence"></a>

$$
 B_k(Z_I)\le i\,2^{k(t_{z'}+1/j)},\qquad
 H_k(Z_I,t_{z'}-1/j)\ge 1/i .
\tag{8.6}
$$

Let $L_N(\mathcal F)$ be the set of accepted values $b\in[2,D_*]$. For each array these inequalities cut out a closed interval, possibly empty, by monotonicity and continuity in the exponent. The finite table gives a finite union of such intervals.

<a id="thm-exact"></a>

### Theorem 8.3 · Exact common values and their supremum

For arbitrary $E$ as above,

<a id="eq-exact"></a>

$$
\begin{aligned}
\mathcal B_\alpha(E;X)
&=\bigcup_{\mathcal F}
\bigcap_{m\ge1}\overline{\bigcup_{N\ge m}L_N(\mathcal F)},\\
\sup\mathcal B_\alpha(E;X)
&=\sup_{\mathcal F}\limsup_{N\to\infty}\max L_N(\mathcal F).
\end{aligned}
\tag{8.7}
$$

Use $\max\varnothing=-\infty$. The right sides contain no unknown forcing functions, trajectory limits or dimensions of response sets. Once the covers are fixed one can use independent finite optimizations. No compatibility between tables at successive $N$ is imposed. The cover indices must stay fixed as $N$ varies. They permit convergence rates to depend on the slope.

**Proof.** We first justify the compatibility test. Let $K=\{y:Gy\le g\}$. This is a compact convex polytope containing zero. Then (8.5) says precisely that

$$
 z\in A K+[-2^{-N},2^{-N}]^{\operatorname{rows}(A)}.
$$

One implication is immediate by multiplication. For the other, separation of a point from a compact convex set would give $w$ with $w^{\mathsf T}z>\max_{y\in K} w^{\mathsf T}Ay+2^{-N}\|w\|_1$. The maximum equals the minimum of $g^{\mathsf T}v$ over $v\ge0$ with $G^{\mathsf T}v=A^{\mathsf T}w$ by finite linear programming duality. Equivalently, at a maximizer $A^{\mathsf T}w$ belongs to the cone of active constraint normals. Otherwise a separating direction improves the objective while maintaining all active inequalities, and a small step preserves the finitely many strict ones. This supplies a violating $v$.

We may normalize any given input by a positive constant so that its supremum and $\alpha$-Hölder seminorm in turns are at most one. Conversely any such function can be scaled into the central branch. Neither operation changes dimensions. For a normalized function $f$ its grid values $y$ belong to $K$. Uniformly for slopes in the table, $Ay$ approximates the linear response at the grid phases and left endpoints. Indeed the tail after $80N$ costs $O(e^{-2N})$ by [(1.2)](01-system.md#eq-decay). On each time step both phase travel and replacement by a grid point cost at most $C(N+1)/M$ in phase distance. The matrix exponential changes by $O(1/M)$ on a step. Including rational rounding, phase sampling and variation across a slope cell, the total Hausdorff error in the maximum norm is at most

$$
C\left[e^{-2N}+N\left(\frac{N+1}{M}\right)^\alpha+\frac N M\right]=o(2^{-N}).
$$

For slope variation one can also integrate $C(t/M)^\alpha e^{-t/40}$ directly. The state norm before rounding is at most $40\sqrt2$ by (1.2). Round $Ay$ to the output lattice to get a retained array for all large $N$. Its cloud at each cell is strictly within $2^{-N}$ of each corresponding phase image.

Two bounded sets within Hausdorff distance strictly less than $2^{-k}$ have $B_k$ and $H_k(\cdot,u)$ comparable in either direction by a factor $27$ for every $u>0$. Each covering cube needs at most itself and its same-level neighbors. Also, for compact $S$,

$$
 \overline{\dim}_{\rm B}S=\limsup_k k^{-1}\log_2 B_k(S),
 \qquad
 \dim_{\rm H}S=\sup\{u>0:\inf_k H_k(S,u)>0\}
$$

with the empty supremum here taken as zero. For the second identity, if the infimum is zero the largest cube in a cheap cover tends to zero with its cost. Conversely if the Hausdorff measure at exponent $u$ is zero, take arbitrarily cheap open ball covers by small balls, pass to finite subcovers by compactness, and replace each ball by a bounded number of comparable dyadic cubes.

Now suppose the dimensions have the prescribed values. For each $j,z'$ every slope in $E_{z'}$ has a finite bound on $B_k 2^{-k(t_{z'}+1/j)}$ and a positive lower bound on $H_k(\cdot,t_{z'}-1/j)$ over all $k$. Take $F_{z'ji}$ to be the slopes in $E_{z'}\cap[-i,i]$ with these bounds at most $i/27$ and at least $27/i$, respectively. These cover. The approximating arrays then satisfy (8.6) at all large stages, proving inclusion in the right side.

Conversely, fix the covers and an increasing subsequence with accepted $b_N\to b$. For each witness array choose $y_N\in K$ by (8.5). Extend it by nearest grid values to the torus. These step functions are bounded by one and the difference between values at distance $r$ is at most $(r+2/M)^\alpha+1/M$. Extract a subsequence converging on a countable dense set. The increment bound and finite nets give uniform convergence to a normalized $C^\alpha$ function $f$. Replacing $y_N$ by the samples of $f$ changes $Ay_N$ by $o(1)$ since the absolute row sums are uniformly bounded by exponential decay and the rounding estimate. Thus for every fixed slope the clouds converge in Hausdorff distance to its response image, using (8.5) and the quadrature estimate. This limit need not have any prescribed convergence rate.

Fix now a slope in $F_{z'ji}$ and a resolution $k$. Eventually it is in range and the distance is smaller than $2^{-k}$. Transfer (8.6) at that fixed $k$ at cost $27$ and let $b_N\to b$. The finite-level cost on the limiting set is continuous in the exponent since the set is bounded. We obtain the bounds with $27i$ and $1/(27i)$, for every $k$. Letting $j\to\infty$ forces the Hausdorff dimension from below and the upper box dimension from above to the same target. Then the lower box dimension also agrees. The subsequence of inputs was selected only once, independently of all the slopes. This proves the first formula. Compactness of $[2,D_*]$ gives the second by choosing a converging subsequence of the stage maxima for each fixed cover. ∎

This formula separates an achievable common value from a supremum. It does not imply that the supremum is always attained or that the mixed-scale number in (8.1) always works for exact equality. In particular it is an infinite variational formula, not a practical finite-time algorithm on arbitrary compact sets. For sets satisfying (8.4) the two optimization problems have the same explicit answer and an attaining input.

### Beyond two prescribed levels

The same compatibility test gives a necessary and sufficient condition for any bounded prescription $D:X\to[2,D_*]$. For every rational $2<u<D_*$ take separate countable bounded covers of $\{D>u\}$ and $\{D<u\}$. For the $i$-th piece of the first cover require $H_k(Z_I,u)\ge1/i$, and for the second require $B_k(Z_I)\le i2^{ku}$. As before test the first $N$ thresholds in an enumeration, the first $N$ pieces, all $k\le N$ and all meeting cells in one retained array. Include also rational lower thresholds $0<u<2$ and upper thresholds $D_*<u<3$ so both endpoints are tested. Existence of fixed covers with successful stages for unbounded $N$ is equivalent to realizability. Necessity uses the strict exponent margins. Sufficiency follows by the very same fixed-$k$ limit and rational approximation. [Section 9](09-spectrum.md) gives a much simpler sufficient condition and an explicit continuum of sharp levels.

---

[← Related work](07-references.md) · [Article contents](README.md) · [A whole spectrum →](09-spectrum.md)
