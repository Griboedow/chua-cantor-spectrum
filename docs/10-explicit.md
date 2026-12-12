# 10. A computable input for a positive-dimensional Cantor set

[Article contents](README.md) · Section 10 of 25

For the base-eight set in [Corollary 4.4](04-random.md#cor-positive-cantor) we can specify every bit of a single input attaining dimension $11/5$. The rule uses integrals over coefficient boxes to choose between zero and one. It requires no random seed. Its cost grows extremely quickly, so the finite experiments in this project use a separate numerical model.

<a id="thm-computable"></a>

### Theorem 10.1 · Deterministic coefficients

Take an integer $r\ge3$ and a rational $1/2<\alpha<1-1/(2r)$. Write $b_*=2^r$, $\beta=\alpha+1/(2r)$ and put

$$
E=\left\{1+\sum_{i\ge1}(u_i+4e_i)b_*^{-i}:
e_i\in\{0,1\},\quad u_i=\mathbf 1_{\{i\text{ is a square}\}}\right\}.
$$

There is a deterministic algorithm, given below, for a scalar $C^{0,\alpha}$ input in channel three. It computes a trigonometric polynomial approximating the input uniformly within any prescribed positive rational tolerance. For every irrational slope the Hausdorff and both box dimensions of the steady trajectory closure agree and equal

$$
\begin{cases}
1+1/\beta,& \lambda\in E,\\
2,& \lambda\notin E .
\end{cases}
$$

The phase-image statement holds for all real slopes. The time distributions on $E$ are exact dimensional as in [Corollary 4.3](04-random.md#cor-rnd-measure). The case $(r,\alpha)=(3,2/3)$ gives $11/5$ on a set of dimension $1/3$. The choice $(4,13/24)$ gives $5/2$ on a set of dimension $1/4$.

## 10.1 · A series with effective tails

Use the unscaled series [(4.1)](04-random.md#eq-rnd-profile), writing $f_n$ for its high blocks, $f^*$ for the sum including the low frequencies and $U_\lambda$ for its linear response. The final input will be $2^{-12} f^*$. For now integrate the real and imaginary parts of the coefficients independently with uniform probability on $[-1,1]$. Write $\mathbb E$ for this integral.

The digit argument in Section 4 works in every indicated base. In particular $E$ contains no rationals, since the digit residues modulo four mark exactly the squares. Let $D_j$ consist of the $2^j$ points with all $e_i=0$ for $i>j$. This is a $b_*^{-j}$-net in $E$. The grid set $P_n$ from Section 4 is computable. For each integer $-2Q_n\le p\le-Q_n$ approximate the minimum of $|p+Q_n\lambda|$ on $E$ using $D_j$ with error at most $Q_n b_*^{-j}$. Equality to $1/2$ would give a rational minimizer. Refinement thus decides each membership, and $E\subset[1,2]$ excludes all other integers.

The level-$i$ cylinders have diameter and separation comparable to $b_*^{-i}$, hence $N_n=|P_n|\asymp Q_n^{1/r}$. At $i=\lceil n/r\rceil$ each cylinder meets at most three grid cells, so $N_n\le 6 Q_n^{1/r}$. For **all** choices of coefficients,

$$
\|f_n\|_\infty\le \sqrt{2N_n}\, Q_n^{-\alpha}/n
\le 4\cdot 2^{-n/4}.
$$

Consequently $\|f^*\|_\infty<25$. Cutting the low series at $k=L$ and the high series at $n=L$, $L\ge2$, gives uniform errors at most $32\cdot 2^{-\lfloor L/4\rfloor}$ for the input and $2048\cdot 2^{-\lfloor L/4\rfloor}$ for the response, by [(1.2)](01-system.md#eq-decay). These deliberately coarse bounds suffice for all the integrals below. The final scaling puts the response strictly inside the central branch.

## 10.2 · What the algorithm tests

Use $j\ge2$, $m\ge1$, $\varepsilon=2^{-j}$, $\rho=(j+1)^{-2}$ and

$$
\chi(t)=\min(1,\max(0,2-t)).
$$

On the uniform square grid $\Gamma_j$ of $64Q_j$ points per angular coordinate starting at zero define the first penalty by

$$
G_j=1-\chi\left(Q_j^\alpha\max_{\theta\in\Gamma_j}|f_j(\theta)|\right).
$$

For $m$ pairs $\theta_i=(a_i,b_i)$ and $\theta'_i$ use normalized Haar measure $\sigma$ and circular differences. Define

<a id="eq-soft-test"></a>

$$
\begin{aligned}
J_{jm}(\lambda,h)
={}&\int
\prod_{i<l}\left(1-\chi\left(\frac{|a_i-a_l|_{\mathbb T}}{\rho}\right)\right)\\
&\times\prod_{i=1}^m
\chi\left(\frac{2\|\theta_i-\theta'_i\|_\infty}{h}\right)
\chi\left(\frac{\|U_\lambda(\theta_i)-U_\lambda(\theta'_i)\|}{3\varepsilon}\right)
\,d\sigma^{2m}.
\end{aligned}
\tag{10.1}
$$

This integral depends continuously on the coefficients. The cutoffs equal one on tuples with first angles separated by at least $2\rho$, phases in each pair within $h/2$, and corresponding states within $3\varepsilon$. The integrand vanishes if any of these conditions fails with the looser bounds $\rho,h,6\varepsilon$, respectively. The second penalty is

$$
H_{jm}=\sum_{\lambda\in D_j} J_{jm}(\lambda,2^{-\lceil\sqrt j\rceil}).
$$

A third penalty lets [Section 12](12-observation.md) use the very same coefficients for observations near $E$. Its size estimate is independent of the dimension proof here. Set $\delta_\lambda=\operatorname{dist}(\lambda,E)$ and

<a id="eq-off-test"></a>

$$
\begin{aligned}
F_\lambda(\varepsilon)&=\varepsilon^2
\max\{\varepsilon^{1/\beta-1},\delta_\lambda^{1-\beta}\},\\
h'_j&=2^{-\lceil\sqrt{j\lceil\log_2(j+1)\rceil}\rceil},\\
H'_{jm}&=\sum_{k=2^{3j}}^{2^{3j+1}}
\frac{J_{jm}(k2^{-3j},h'_j)}{F_{k2^{-3j}}(\varepsilon)^m}.
\end{aligned}
\tag{10.2}
$$

The first term in the maximum keeps every denominator positive. The distance is computable using the same nets $D_i$.

## 10.3 · Selecting the bits

Normalize each penalty $Y$ at level $j$ by

$$
R_j(Y)=\frac{Y}{\mathbb E Y+2^{-j^2}} .
$$

This choice is important. Each normalized penalty has mean at most one regardless of the constants in the small-ball estimates. Form the nonnegative sum

<a id="eq-cost"></a>

$$
W=\sum_{j\ge2}\frac1{j^2}
\left(R_j(G_j)+\sum_{m\ge1}
\frac{R_j(H_{jm})+R_j(H'_{jm})}{m^2}\right).
\tag{10.3}
$$

Then $\mathbb E W\le 5$. Omitting $j>K$ or $m>K$ costs at most $8/K$ in mean by the integral test. On a cylinder fixing $s$ binary digits, the **conditional** mean of the omitted part is at most $2^s 8/K$. Thus conditional means of $W$ can be computed without any rate in Lemma 4.2.

List complex variables in stages $n=1,2,\ldots$, first $Z_n$, then all $Z_{n,p,k}$ in increasing $(p,k)$ order for $n\ge2$. List each real part before its imaginary part. For real coordinate $i$ use bits $d_{il}$ with value

$$
-1+2\sum_{l\ge1}d_{il}2^{-l}.
$$

First set the first two bits of both $\operatorname{Re}Z_1$ and $\operatorname{Re}Z_2$ to one. This fixes four bits and ensures nonzero low coefficients. Order the remaining pairs $(i,l)$ by increasing $i+l$, breaking ties by increasing $i$.

Given $s\ge4$ fixed bits, compute the conditional mean of $W$ on **each** child cylinder to absolute error at most $2^{-s-3}$. Select the child with smaller rational approximation, choosing zero on ties. Repeat indefinitely.

Here are precise evaluation conventions to make the output reproducible.

1. For a requested error $q$ on a cylinder with $t$ bits fixed, take the least integer $K\ge2$ for which $2^t8/K\le q/2$. Enclose the conditional mean of the finite sum through $K$ by rational intervals of width at most $q/2$ and return the midpoint. The denominators use unconditional means throughout.
2. For $L=2,3,\ldots$, try Fourier cutoffs $l=2,\ldots,L$ in ascending order, returning the first qualifying midpoint. For $U_\lambda$ use cutoff $l$ and the symmetric componentwise tail enclosure of Section 10.1 at $l$. Always use the entire finite block for $G_j$. Evaluate the response by multiplying each complex mode by [(4.3)](04-random.md#eq-rnd-v) before taking real parts. Partition each angular coordinate in turns and each normalized coefficient coordinate $(x+1)/2$ into $2^L$ equal cells. For a constrained coordinate refine instead to $2^{\max(L,l_*)}$ cells, where $l_*$ is its largest fixed bit position, and average only over cells consistent with those bits. Coordinates absent from the finite integrand integrate out. Average interval bounds over the product cells with equal weights, using the displayed formulas in their given order.
3. Use ordinary closed interval arithmetic with exact rational endpoints, componentwise for complex numbers, dividing by a complex number via its conjugate and squared modulus. Use the extrema of each elementary real operation on its interval arguments, rounding roots and rational powers outwards to multiples of $2^{-L}$ by integer comparisons. Use $\pi=4\arctan(1)$ enclosed by consecutive partial sums of lengths $L,L+1$ of its alternating series. For sine and cosine use the degree-$L$ Taylor polynomial at zero evaluated at the lower endpoint $x$, with symmetric error $|x|^{L+1}/(L+1)!$ plus the argument interval width, clipped to $[-1,1]$. For digits in the nets retain through $\max(L,j)$ and add the interval $[0,b_*^{-\max(L,j)}]$ for the tail. For distances to $E$ minimize over $D_L$ and allow a further error $b_*^{-L}$. Use Euclidean lengths by squared coordinates, circular distances by the minimum of the two arc lengths, and intersect known nonnegative quantities with $[0,\infty)$. If division cannot yet be certified, skip this trial $(L,l)$.

The two indices allow the work on elementary functions and grid cells to advance independently of the Fourier truncation. For fixed cutoff the finite continuous expressions on compact boxes have convergent interval enclosures as $L$ increases, with the explicit tail error still included. All transfer denominators are nonzero by stability. For a prescribed finite collection of penalties the effect of the Fourier tails tends uniformly to zero as the cutoff grows, by the Lipschitz cutoffs and the strictly positive lower bounds in the normalizations. Thus the search terminates. This convention also avoids needing to decide equality of real conditional means.

The true mean on the selected child is at most the parent mean plus $2^{-s-2}$ because the two child means average to the parent mean. The initial cylinder has mean at most $16\mathbb E W$. Along the chosen path every conditional mean is therefore less than $81$. Each **finite** subsum of $W$ is continuous in the bits by uniform convergence of the series for $U_\lambda$. Its conditional means tend to its value on the selected path, since every bit is eventually fixed. They are bounded by the conditional means of $W$. Taking the supremum of finite subsums proves $W\le81$ at that specific path. In particular,

<a id="eq-bit-bound"></a>

$$
Y\le81 j^2m^2\left(\mathbb E Y+2^{-j^2}\right),
\quad Y=H_{jm},H'_{jm},
\tag{10.4}
$$

and the same bound holds for $G_j$ with $m=1$. Computing sufficiently many bits of finitely many coefficients and using the effective tail bound now gives polynomial approximants to the input with any requested uniform error.

## 10.4 · Why this one path works for every slope

By the Hoeffding estimate in [Section 4.1](04-random.md), the probability that a given grid value exceeds $Q_j^{-\alpha}$ in absolute value is at most $2\exp(-c j^2)$. Hence $\mathbb E G_j\le 2(64Q_j)^2\exp(-c j^2)$. The selected $G_j$ tends to zero by [(10.4)](10-explicit.md#eq-bit-bound). The two coordinate degrees are at most $3Q_j,Q_j$. Bernstein's inequality and nearest grid points show that the grid maximum is at least $(1-4\pi/64)\|f_j\|_\infty$. Thus $\|f_j\|_\infty\le4Q_j^{-\alpha}$ eventually. Summing the usual increment bounds gives $f^*\in C^{0,\alpha}$.

The deterministic estimates of Section 4.1 give the upper bound $1+1/\beta$ everywhere and $C^1$ regularity off $E$. Since $Z_1 Z_2\ne0$, its rank calculation gives dimension two there.

Fix $\beta<\gamma<1$ and $0<\tau<d_\gamma=1+1/\gamma$. Choose an integer $m$ with $m(d_\gamma-\tau)>1$. For this fixed $m,\gamma$ the width $h=2^{-\lceil\sqrt j\rceil}$ eventually satisfies $h\le c\rho^A$ for **any** fixed positive constants $c,A$. Thus [Lemma 4.2](04-random.md#lem-rnd-separated) and [(4.6)](04-random.md#eq-rnd-moment), with response radius $6\varepsilon$, give

$$
\mathbb E H_{jm}\le C 2^j \rho^{-A}\varepsilon^{m d_\gamma}.
$$

By [(10.4)](10-explicit.md#eq-bit-bound), for every sufficiently large $j$ the selected path satisfies $H_{jm}<\rho^m\varepsilon^{m\tau}$. The strict exponent gap absorbs every polynomial in $j$.

For any $\lambda\in E$ select $\lambda'\in D_j$ within $b_*^{-j}$. By [(4.2)](04-random.md#eq-rnd-continuity), $\|U_\lambda-U_{\lambda'}\|_\infty\le C\varepsilon^{r\alpha}\le\varepsilon$ eventually. Consequently, any pair at response distance at most $\varepsilon$ for $\lambda$ has distance at most $3\varepsilon$ for $\lambda'$. Write $M(\theta)$ for the Haar area of points within phase distance $h/2$ and response distance $\varepsilon$ of $\theta$ for $\lambda$. If $\sigma\{M>\varepsilon^\tau\}>8m\rho$, we could successively choose $m$ such centers with first angles separated by $2\rho$, with product area at least $\rho^m$. At each choice the discarded strips cost at most $4m\rho$. Their partners contribute a factor greater than $\varepsilon^{m\tau}$ to [(10.1)](10-explicit.md#eq-soft-test) at $\lambda'$, a contradiction. This proves $\sigma\{M>\varepsilon^\tau\}\le8m\rho$ uniformly on $E$.

The exceptional areas are summable. The partition argument after [(4.7)](04-random.md#eq-rnd-bad) bounds the mass of each ball of radius $\varepsilon/2$ under the restricted pushforward by $C h^{-2}\varepsilon^\tau$. Here $\log h^{-2}=O(\sqrt j)=o(j)$, so every smaller exponent still follows. Taking $\gamma\downarrow\beta$ and $\tau\uparrow1+1/\beta$ proves the Hausdorff lower bound at every slope in $E$. The increasing restrictions and differentiation argument of Corollary 4.3 give the stated local dimensions as well. Constant rescaling preserves all these conclusions. ∎

## 10.5 · A computable input with a continuum of sharp levels

<a id="cor-computable-spectrum"></a>

### Corollary 10.2 · Deterministic sharp spectra

For rational $1/2<\alpha<1$, the complete continuum of sharp levels in [Theorem 9.2](09-spectrum.md#thm-full-spectrum) can be produced by one computable input. The three-value example of Section 9.3 also has a computable realization. Both realizations retain the exact local dimension conclusions of Section 9.

**Proof.** In this subsection $E,x,c=2(1-\alpha)$ refer to the binary coding of Section 9.2. List the rationals $y_i$ in $(0,c)$ by increasing reduced denominator and then numerator, and set

$$
K_i=\{\lambda\in E:x(\lambda)\le y_i\}.
$$

These sets are computably compact in a concrete sense. To test a length-$n$ prefix of the digits of $\lambda$, check its prescribed marker and zero positions. The control digits already present are an initial segment $z_1,\ldots,z_k$. With $a=c\sum_{l\le k}z_l2^{-l}$ they permit exactly the **closed** interval $[a,a+c2^{-k}]$ of values of $x$. Intersect it with $[0,y_i]$ and with $[v_l,c]$ at every ordinary position $l$ of the prefix carrying a one. This is a finite rational test. If the intersection is nonempty, use its left endpoint to complete the control digits, using the terminating binary expansion of the normalized remaining fraction when possible and all ones for fraction one. Set all subsequent free and ordinary digits to zero. This supplies one computable member of $K_i$ per feasible prefix. Conversely the intersection conditions are necessary.

Write $D_{ij}$ for the representatives from prefixes of length $3j$. They form a $2^{-3j}$-net with at most $2^{3j}$ points. No member of $K_i$ is rational by the marker argument of Section 9.2. Consequently the distance test of Section 10.1 computes the exact grid sets $P_{i,n}$ of Section 9.1, with no undecidable boundary cases.

Use the series [(9.2)](09-spectrum.md) with both low families, weights $2^{-i}$, indices $i\le n$ and amplitudes

$$
b_{i,n}=\frac{2^{-i}Q_n^{-\alpha}}
{n\sqrt{N_{i,n}+Q_n^{y_i}}}.
$$

For the three-value example replace the list by the three entries $0,8/39,16/33$ in that order, use equality $x=y_i$ in the definition of $K_i$, and replace $[0,y_i]$ by $\{y_i\}$ in the prefix test. Omit the missing indices. In this case only the union of the three fibers is exceptional.

Here are all changes to the selection algorithm.

- Enumerate the two low coefficients in order $q=0,4$ at each stage, followed by the high labels in increasing $(i,p,k)$ order. Fix the initial four bits in the $q=0$ family as before. Since $N_{i,n}\le 2Q_n$, the absolute input tail after level $L$ is bounded by $3\cdot 2^{-L}+2z^{L+1}/(1-z)$, where $z=2^{1/2-\alpha}<1$. Use $64$ times this bound for the response tail and scale the final input by $(1-z)2^{-12}$. Its norm is less than $5\cdot 2^{-12}$.
- Use $G_j$ for the **sum** of the level-$j$ high packets. Replace $H_{jm}$ by $H_{jmi}$ formed with the net $D_{ij}$. Replace $H'_{jm}$ by $B_{jmi}$, the sum of exactly the same integrals $J_{jm}(\lambda,2^{-\lceil\sqrt j\rceil})$ over the grid $2^{-3j}\mathbb Z\cap[-i,i]$. Use every $i\ge1$ for $B_{jmi}$ even for the finite list.
- In [(10.3)](10-explicit.md#eq-cost) sum these two new families over $i$ with additional weight $i^{-2}$. The mean is at most $9$ and the mean of the tail beyond the cube $j,m,i\le K$ is at most $20/K$, by the same integral test. Use this new tail bound in the bit rule. Then [(10.4)](10-explicit.md#eq-bit-bound) holds with factor $145 j^2m^2 i^2$ for the two families and $145j^2$ for $G_j$. In the integrals compute representative slopes to level $\max(L,3j)$ with the corresponding binary tail bound.

At fixed phases the sum of the squared bounds for all independent level-$j$ high summands is $O(Q_j^{-2\alpha}/j^2)$, by the squared weights. Hence the grid proof gives $C^{0,\alpha}$ for this selected input too. For each fixed $i$ the box bound from Section 9.2 gives $N_{i,n}\le Q_n^{y_i+o(1)}$. Thus the moment proof on $K_i$ in Section 9.1 applies with any $\alpha+y_i/2<\gamma<1$. For $B_{jmi}$ use the baseline estimate there with exponent two on $[-i,i]$. In each instance the number of net points is $O_i(2^{3j})$. The proof in Section 10.4 therefore works with $m(d_\gamma-\tau)>3$ for $H_{jmi}$ and $m(2-\tau)>3$ for $B_{jmi}$. This gives the baseline two everywhere and the lower bound $1+1/(\alpha+y_i/2)$ everywhere on $K_i$, for Hausdorff dimension and for lower local dimension almost everywhere. At each $x<c$ let $y_i$ decrease to $x$ from above, or use the fiber itself in the finite example.

Finally the simpler weights here suffice for the upper bounds. Outside the compact support of the prescription every packet is separated from the given slope by a common positive distance. The absolute gradient estimate of Section 9.1 gives $C^1$ response there. At a point in the support with $x>0$, fix $0<y<x$. Every packet with $y_i\le y$ is separated from that point by at least its distance to the compact set $\{\lambda\in E:x(\lambda)\le y\}$. Their combined response is again $C^1$. For the remaining packets the harmonic sum bounds the level-$n$ response by $C Q_n^{-\alpha-y/2}$ after summation over $i$. The phase rectangles give upper box dimension and upper local dimension at most $1+1/(\alpha+y/2)$. Let $y\uparrow x$. At $x=0$ the basic exponent $\alpha$ suffices. This proves all claims. ∎

## 10.6 · A deterministic continuation of the finite experiment

<a id="cor-prefix"></a>

### Corollary 10.3 · Extending prescribed coefficients

In Theorem 10.1 fix any finite initial stages of the series, through $K\ge2$, to rational complex labels whose real and imaginary parts lie in $[-1,1]$. Assume $Z_1 Z_2\ne0$. There is a computable completion with all conclusions of Theorem 10.1, also satisfying [the covering law of Section 12](12-observation.md#thm-cantor-cover).

**Proof.** Integrate only the remaining variables and apply the bit rule to those variables starting at $s=0$ with no bits fixed. The same conditional-mean bound follows, since the initial mean is at most five. The grid estimate applies for $j>K$. In Lemma 4.2 all sufficiently high blocks are free. In the low family multiply each interpolating polynomial by $z^K$ and expose coefficients with $K<k\le K+6m$. The vanishing orders at all other endpoints are preserved. Each triangular diagonal gains only a factor of modulus one. For the growing moments of Section 12.2 the high levels there satisfy $2^n\ge1/(3h'_j)$, so eventually $n>K$. The shifted low polynomials have the same absolute coefficient sums and degree at most $K+6m$. Up to four angular derivatives therefore cost at most an extra factor $(1+K+6m)^4$. Conversion back to coefficients costs at most $C 2^{K+6m}(1+K+6m)^3$ in the low family. The inverse and error estimates of Section 12.2 retain their orders with constants depending on $K$, reducing its $c_0$ if necessary. Thus the mean bounds used in Sections 10.4 and 12.3 apply to the recomputed penalties. ∎

For example, take the normalized labels drawn by [the numerical model](../src/series.py) with `make_series(max_level=10, seed=7)`. Treat the two binary64 outputs of each uniform draw as exact dyadic rationals, before weighting by the analytic Fourier amplitudes. With NumPy 2.3.5 the real parts of $Z_1,Z_2$ are respectively $2682877045753237/2^{52}$ and $411408858417161/2^{51}$, both nonzero. Keep the model's scale $1/16$ for this entire series. For this base-eight example with $\alpha=2/3$ we have $N_n\le2^{\lfloor n/3\rfloor+1}$ because the first $\lfloor n/3\rfloor+1$ octal digits determine the nearest grid point. Thus the full unscaled input has absolute coefficient sum at most $1+\sqrt2+\sum_{n\ge2}2^{-n/2}<4.13$. By [(4.3)](04-random.md#eq-rnd-v), with $t=\xi^2$,

$$
\|v(\xi)\|^2=
\frac{3.2928+6.0544t+t^2}
{1.2544+130.812416t+23.6944t^2+t^3}<4 .
$$

The same absolute coefficient bound gives a full scaled response of norm less than $2\cdot4.13/16<1$, hence confinement. For **any** completion, the uniform input truncation error at level ten is at most

$$
\frac1{16}\left(\sqrt2\,2^{-10}
+\frac{2}{11}\frac{2^{-11/2}}{1-2^{-1/2}}\right)
<0.000944 .
$$

The uniform state error is less than $0.001888$ by the same transfer bound. These estimates concern the exact weighted series and exclude floating-point roundoff. The deterministic continuation uses the bit rule after level ten. Continuing the pseudorandom stream gives no such dimension guarantee.

---

[← Dimension spectra](09-spectrum.md) · [Article contents](README.md) · [Switching branches →](11-switching.md)
