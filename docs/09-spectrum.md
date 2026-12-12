# 9. A whole spectrum from one input

[Article contents](README.md) · Section 9 of 19

Fix $\alpha=2/3$. Can one circuit give dimensions $2.5$, $2.3$ and $2.1$ on three disjoint Cantor sets, with dimension $2$ at every other irrational ratio? Yes. In fact a single input can give every dimension in $[2,2.5]$, with each level above two as large in Hausdorff dimension as [Theorem 3.1](03-bound.md#thm-direction-bound) permits.

Throughout this chapter $1/2<\alpha<1$. Write

$$
D_* = 1+1/\alpha,\qquad
d(t)=\frac{2}{t-1}-2\alpha \qquad (2\le t\le D_*).
$$

A dimension prescription $D$ refers to the phase image $S_\lambda$ of [Section 1](01-system.md). At irrational ratios it therefore describes the closure of a single steady trajectory. All the examples below put their exceptional sets entirely among the irrationals.

## 9.1 · A prescription theorem

A function is of **Baire class one** if it is a pointwise limit of continuous functions. In particular every bounded upper semicontinuous function on the line has this property, by approximation from above with $\sup_y(D(y)-n|x-y|)$.

<a id="thm-spectrum"></a>

### Theorem 9.1 · Assigning the dimension at every slope

Let $D:\mathbb R\to[2,D_*]$ be of Baire class one. Suppose

$$
\dim_{\rm P}\{\lambda:D(\lambda)>t\}\le d(t)
\qquad (2<t<D_*).
\tag{9.1}
$$

There exists one arbitrarily small scalar $C^{0,\alpha}$ input in channel three for which, at every $\lambda$,

$$
\dim_{\rm H}S_\lambda
=\underline{\dim}_{\rm B}S_\lambda
=\overline{\dim}_{\rm B}S_\lambda
=D(\lambda).
$$

The pushforward of normalized phase area by $U_\lambda$ is exact dimensional of dimension $D(\lambda)$ for every $\lambda$.

Conversely, every such common image dimension function is of Baire class one and satisfies (9.1) with Hausdorff dimension in place of packing dimension. Moreover (9.1) is necessary with $d_s$ from [Section 8](08-compact.md#thm-profile-upper) in place of packing dimension, where $s=2(1-\alpha)$ and we take the supremum over nonempty bounded truncations. This follows by applying Theorem 8.1 on those truncations. Thus the criterion is necessary and sufficient if the Hausdorff and packing dimensions of all strict superlevel sets agree, or if each such set satisfies the local counting condition (8.4). The [general finite-table criterion](08-compact.md#thm-exact) also works without either regularity condition.

**Necessity.** The Hausdorff estimate follows from [inequality (3.1)](03-bound.md#eq-slope-h). For $r>0$ define

$$
V_r(\lambda)=\int_{\mathbb R^3}
\max\{0,1-\operatorname{dist}(x,S_\lambda)/r\}\,dx .
$$

This is continuous in $\lambda$ by [the slope continuity estimate](04-random.md#eq-rnd-continuity) and the uniform boundedness of the images. We have $V_r\asymp r^3 N_r(S_\lambda)$. Indeed, radius-$r$ balls from a cover doubled in radius cover the integrand's positive set. Conversely, a maximal $r$-separated family has at least $N_r$ members, and their disjoint open balls of radius $r/2$ have integrand at least $1/2$. Consequently $D$ is the pointwise limit of the continuous functions $\log(V_r/r^3)/\log(1/r)$ along $r=2^{-n}$.

### Separating high and low targets

**Sufficiency.** For each rational $t\in(2,D_*)$ the strict sets $\{D>t\}$ and $\{D<t\}$ are countable unions of compact sets. Indeed, if $D_n\to D$ pointwise with $D_n$ continuous, then $D>t$ means $D_n\ge t+1/m$ eventually for some positive integer $m$. Take a countable union over $m$, the starting index and intervals $[-k,k]$ for positive integers $k$. Use $D_n\le t-1/m$ for the other set.

For every such $t$ and every integer $\ell\ge1$, cover $\{D>t\}$ by countably many nonempty compact subsets of upper box dimension at most $d(t)+1/\ell$. For this, intersect its compact pieces with a packing-dimension cover as in [Theorem 4.5](04-random.md#thm-rnd-packing), then take closures within the compact pieces. Taking closures preserves upper box dimension. List the resulting sets as $H_j$, with labels $t_j,\ell_j$. Independently list compact pieces $F_i$ covering the sets $\{D<u_i\}$ for all rational thresholds $u_i\in(2,D_*)$, keeping each piece inside its designated set. Omit empty pieces from both lists.

If $t_j\ge u_i$, the sets $H_j$ and $F_i$ are disjoint. Define

$$
\begin{aligned}
M_j&=2+\max_{\lambda\in H_j}|\lambda|,\\
\delta_j&=\min\big(\{1\}\cup
\{\operatorname{dist}(H_j,F_i):i\le j,\ u_i\le t_j\}\big),\\
w_j&=2^{-j}\delta_j/M_j^2 .
\end{aligned}
$$

Every $w_j$ is strictly positive. For a fixed set $F_i$, every $j\ge i$ with $t_j\ge u_i$ satisfies $\delta_j\le\operatorname{dist}(H_j,F_i)$. This will make the combined response of those packets differentiable on the phase torus at every slope in $F_i$.

### One random series

Use $Q_n=2^n$, $n\ge2$. At level $n$ include indices $j\le n$ with $M_j\le Q_n$ and set

$$
\begin{aligned}
P_{j,n}&=\{p\in\mathbb Z:\min_{\lambda\in H_j}|p+Q_n\lambda|\le1/2\},\\
N_{j,n}&=|P_{j,n}|,\qquad
b_{j,n}=\frac{w_jQ_n^{-\alpha}}{n\sqrt{N_{j,n}+Q_n^{d(t_j)}}}.
\end{aligned}
$$

For phases $(a,b)$ take

$$
\begin{aligned}
f(a,b)&=\operatorname{Re}\sum_{q\in\{0,4\}}\sum_{k\ge1}
2^{-k}Z_{q,k} e^{i(ka+qb)}
+\sum_{n\ge2}\sum_{j\ {\rm included}} f_{j,n}(a,b),\\
f_{j,n}(a,b)&=b_{j,n}\operatorname{Re}\sum_{p\in P_{j,n}}\sum_{k=1}^n
2^{-k} Z_{j,n,p,k}e^{i((p+k)a+Q_n b)} .
\end{aligned}
\tag{9.2}
$$

All real and imaginary parts are independent and uniform on $[-1,1]$, including those attached to identical frequencies under distinct labels. The first two families supply the baseline dimension two. Empty lists of high targets simply give no high packets.

Since $N_{j,n}\le C M_jQ_n$, the absolute coefficient sum of a packet is bounded by

$$
C b_{j,n}N_{j,n}\le C w_j M_j^{1/2} Q_n^{1/2-\alpha}/n.
$$

This is summable in both indices. At fixed phases, the squared bounds for its independent centered summands total at most $C w_j^2 Q_n^{-2\alpha}/n^2$. The grid and Hoeffding argument of [Section 4.1](04-random.md) gives, almost surely,

$$
\|f_{j,n}\|_\infty\le C w_j Q_n^{-\alpha}
$$

simultaneously for all included packets. Indeed the coordinate degrees are at most $C M_j Q_n\le C Q_n^2$, so the sum of the failure bounds is at most $\sum_n C n Q_n^4 e^{-c n^2}<\infty$ and a random constant absorbs finitely many failures. Bernstein's inequality and $\sum_j M_j w_j<\infty$ give a level-$n$ increment bound $C Q_n^{-\alpha}\min(1,Q_n|\Delta\theta|)$. Summation proves $f\in C^{0,\alpha}$. After the proof a common positive scaling of the series gives any desired small norm and keeps the response in the central branch.

### The upper bound at a low target

Fix $\lambda\in F_i$. For every packet with $t_j<u_i$, its response has supremum bounded by

$$
C n b_{j,n}\le C w_j Q_n^{-1/(u_i-1)} .
$$

This follows by summing the [resolvent bound (4.3)](04-random.md#eq-rnd-v) over the distinct integers $p$ for each $k$, using $\log(2+N_{j,n})\le Cn$ and $\alpha+d(t_j)/2=1/(t_j-1)$. Bernstein's inequality and the same increment argument give a combined response of Hölder exponent $1/(u_i-1)$.

For $t_j\ge u_i$ let $\Delta=\operatorname{dist}(H_j,F_i)>0$. Every frequency of this packet satisfies

$$
(1+|p+k+\lambda Q_n|)^{-1}\le C n/(Q_n\Delta).
$$

For $Q_n\Delta> 2(n+1)$ use the triangle inequality, and otherwise use the bound one on the left. The sum of the absolute gradient coefficients of the response to this packet is thus at most

$$
C M_j Q_n b_{j,n} N_{j,n}\frac{n}{Q_n\Delta}
\le C\,\frac{M_j^{3/2}w_j}{\Delta}Q_n^{1/2-\alpha}.
$$

For $j\ge i$ the prefactor is at most $C2^{-j}$ by the choice of $\delta_j$. Each of the finitely many earlier indices has its own positive separation. This proves convergence of the derivative series for these packets.

The derivative along the flow is bounded by the response equation. The rectangle covering from [Section 1](01-system.md) now gives $\overline{\dim}_{\rm B}S_\lambda\le u_i$. Every rational threshold above $D(\lambda)$ and below $D_*$ supplies such a piece containing $\lambda$. Taking the infimum, or using the general bound $D_*$ at the top endpoint, proves the desired upper bound. The same rectangles give upper local dimension at most $D(\lambda)$ at every image point, as in [Corollary 4.3](04-random.md#cor-rnd-measure).

### Lower bounds without cancellation

Fix $j$. For all sufficiently large $n$ this packet is present, and $N_{j,n}\le Q_n^{d(t_j)+1/\ell_j+o(1)}$. Hence

$$
b_{j,n}\ge c_{j,\gamma}Q_n^{-\gamma}
\quad\text{if}\quad
\frac1{t_j-1}+\frac1{2\ell_j}<\gamma<1.
$$

On $H_j$, apply [Lemma 4.2](04-random.md#lem-rnd-separated) with the $q=0$ family and the packets of this one index. All other terms contribute a fixed translation after conditioning. Take the pair distance cutoff small enough that the selected levels are present. The net and mass argument of [Section 4.3](04-random.md#eq-rnd-moment) then gives the lower bound $1+1/\gamma$ for Hausdorff dimension and for lower local dimension almost everywhere, simultaneously on $H_j$. Take the countable intersection over $j$ and admissible rational $\gamma$. For any $2<t<D(\lambda)$ rational, the point $\lambda$ belongs to some such piece at every sufficiently large cover index $\ell$. Letting $\ell\to\infty$ gives the lower bound $t$. Taking the supremum yields $D(\lambda)$ whenever this exceeds two.

For completeness the baseline two also holds where arbitrarily high targets accumulate. On a bounded slope interval, the two low families alone give the joint estimate [(4.4)](04-random.md#eq-rnd-joint) with denominator scale

$$
T=\max(|a-a'|_{\mathbb T},|b-b'|_{\mathbb T})
$$

for each pair. Here are the details of the modification. Use the polynomials of Lemma 4.2 with $m$ pairs separated in first angle by $\rho$, with short signed differences $s=a-a'$ and $v=b-b'$. Ignore pairs with $T\le u$. If $|s|\ge c_0\rho^K T$, the $q=0$ argument divided by $s$ gives a right inverse after normalization by $T$ at additional cost at most $c_0^{-1}\rho^{-K}$. Otherwise $|v|=T$. Use $q=4,p=0$ and the three columns of orders $0,1,2$ of the lemma. The triangular transfer matrix and its inverse are uniformly bounded on the chosen interval since $\xi=4\lambda$ is bounded. Once that matrix is removed the normalized difference is the jet matrix multiplied by $(e^{4ib}-e^{4ib'})/T$ plus an error of norm $O_m(|s|/T)$. The multiplier has modulus bounded below for sufficiently small pairs. Choose $K>18(m-1)$ and then $c_0>0$ small, so the error is absorbed by the jet inverse bound in Lemma 4.2. The polynomial for each pair still vanishes to order three at all other pairs' endpoints. The same minor and density argument proves the estimate.

The integral of $\min(1,u^3/T^3)$ over the two differences is $O(u^2)$. Thus [(4.6)–(4.7)](04-random.md#eq-rnd-moment) apply with exponent two, choosing $m(2-\tau)>2/\alpha$ for each $0<\tau<2$. The slope estimate [(4.2)](04-random.md#eq-rnd-continuity) holds for the full input. Exhausting the slope line by bounded closed intervals and taking $\tau\uparrow2$ gives the baseline simultaneously. The restricted-measure differentiation argument of Corollary 4.3 applies unchanged. This completes the proof of Theorem 9.1. ∎

## 9.2 · Saturating every level at once

<a id="thm-full-spectrum"></a>

### Theorem 9.2 · A continuum of sharp Cantor levels

There is a single input as above with an irrational Cantor set $E$ on which the common dimension varies continuously over $[2,D_*]$. Elsewhere the phase image has dimension two. For **every** $2<t\le D_*$ the exact level $\{\lambda:D(\lambda)=t\}$ is itself an irrational Cantor set whose Hausdorff, packing and box dimensions all equal $d(t)$.

**Proof.** Write $c=2(1-\alpha)$. For a binary control sequence $(z_k)_{k\ge1}$ put

$$
x=c\sum_{k\ge1}z_k2^{-k},\qquad
\lambda=1+\sum_{n\ge1}a_n2^{-n}.
$$

At positions starting with $k^3$, reserve consecutive digits as follows.

| Position | Digit |
|---|---|
| $k^3$ | $1$ |
| $k^3+1,\ldots,k^3+k$ | $0$ |
| $k^3+k+1$ | $z_k$ |
| $k^3+k+2$ | Any binary digit |

These disjoint blocks occupy $O(n^{2/3})$ of the first $n$ digits. At every remaining position $n$ let $v_n$ be the number obtained by reversing the binary digits of $n$ after the binary point. For example $6=(110)_2$ gives $v_6=(0.011)_2$. Allow $a_n$ to be either digit when $v_n\le x$ and require $a_n=0$ otherwise.

The sequence $v_n$ visits each half-open dyadic interval of length $2^{-m}$ with frequency $2^{-m}$, since membership prescribes a single residue modulo $2^m$. Dyadic approximation therefore gives density $x$ for $\{n:v_n\le x\}$, also after discarding the reserved positions.

The conditions are closed in the space of digit sequences, because a one at an ordinary position requires $x\ge v_n$. Every expansion contains infinitely many ones and arbitrarily long runs of zeros. Thus all ratios are irrational, and the binary coding is a homeomorphism onto its compact image $E$. The extra free digit in each reserved block prevents isolated points, even at $x=0$. Hence $E$ and every fiber at fixed $x$ are Cantor sets.

For fixed $x$ there are at most two control sequences. For either choice the number of free positions up to $n$ is $nx+o(n)$. The corresponding $2^{nx+o(n)}$ dyadic intervals give the box upper bound $x$. Fair independent choices at free positions assign each permitted interval mass $2^{-nx+o(n)}$. An interval of length $2^{-n}$ meets at most three such dyadic intervals, giving the Hausdorff lower bound for every exponent below $x$. At zero the lower bound is automatic. Moreover all fibers with $x\le y$ together have upper box dimension at most $y$, since only positions with $v_n\le y$ and the zero-density reserved positions can vary.

Set $D=1+1/(\alpha+x/2)$ on $E$ and $D=2$ outside. This is continuous on $E$ and upper semicontinuous on the line. The strict superlevel at $t>2$ consists on $E$ of fibers with $x<d(t)$, so (9.1) holds. Theorem 9.1 realizes this prescription. The exact level above two is precisely the fiber at $x=d(t)$. The upper bound [in (3.1)](03-bound.md#eq-slope-h) is attained at every such level. ∎

## 9.3 · Just three exceptional values

For $\alpha=2/3$, retain only the following three compact fibers of the same coding.

| Dimension of the response | Fiber parameter $x$ and dimension of the slope set |
|---|---|
| $5/2$ | $0$ |
| $23/10$ | $8/39$ |
| $21/10$ | $16/33$ |

Assign two everywhere else. This new prescription is upper semicontinuous and still satisfies (9.1) since every strict superlevel above two has only shrunk. Apply Theorem 9.1 once to obtain a single input with exactly those three exceptional values. In both examples rational parameters have periodic single trajectories, irrespective of the dimension of their full phase images.

[Corollary 10.2](10-explicit.md#cor-computable-spectrum) gives deterministic coefficient rules for both examples when $\alpha$ is rational.

---

[← Compact sets](08-compact.md) · [Article contents](README.md) · [Deterministic construction →](10-explicit.md)
