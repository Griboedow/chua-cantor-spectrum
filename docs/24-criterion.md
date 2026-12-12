# 24. Exactly which frequency sets support arbitrarily many observations?

[Article contents](README.md) · Section 24 of 25

A phase torus has only two coordinates. In the previous constructions an observer could nevertheless collect arbitrarily many readings with a joint density. Here is a criterion for the set of ratios where this can happen. The same scalar signal will work for the circuit, the entire bank of memory variables, and mixtures of their readings at different times.

Use [the central Chua equation](01-system.md#eq-response) with input $e_3 f$ and, in parallel, the equations of [Section 22](22-memory.md),

$$
\dot b_j=-j b_j+2^{-j}f,\qquad j=1,2,\ldots .
$$

Here $b_j$ denotes a memory coordinate, distinct from the second phase $b$. Each device can be used alone. A **reading** specifies one coordinate among $x,y,z,b_1,b_2,\ldots$ and one real time. In a finite list the same coordinate can recur at different times, and different coordinates can be read simultaneously. Identical coordinate-time pairs are excluded. Write $\mu_{\lambda,L}$ for the law of the list $L$ when the initial phase has normalized Haar distribution. At irrational ratios it is also the limiting empirical distribution under common time translations along every steady trajectory.

<a id="thm-criterion"></a>

### Theorem 24.1 · A packing dimension criterion

Let $E$ be a nonempty compact set of irrational numbers. The following conditions are equivalent.

1. $\dim_{\rm P}E=0$.
2. There is a continuous scalar drive for which, at every $\lambda\in E$, lists of arbitrarily large length have laws with a nonzero absolutely continuous component in their full Euclidean space. The lists may depend on the ratio.
3. There is a single arbitrarily small continuous scalar drive for which at every $\lambda\in E$ **every** finite list has a compactly supported $C^\infty$ density in its full Euclidean space. Off $E$, at each other irrational ratio, every such list of length at least two has an image of Hausdorff and box dimensions exactly two.
4. There is a continuous drive for which, at every $\lambda\in E$, the law of the **one-second trace** of $x$ in $L^2[0,1]$ assigns full mass only to sets of infinite Hausdorff dimension. Any fixed positive duration works.

The claim about every list in condition 3 includes any prescribed set of distinct delays of the single physical coordinate $x$. We will give the proof of the off-set rank statement for all coordinate pairs below. At a ratio in $E$ each list image contains a ball, since a continuous probability density is positive on a nonempty open set. The size of the ball may depend on the list.

The scalar-input Chua response in the necessity direction is the stable linear convolution, as in [Section 1](01-system.md). The sufficiency construction makes that solution an actual locally exponentially attracting solution of the nonlinear circuit. Neither a switching theorem nor a density in the infinite-dimensional space is claimed here.

## 24.1 · An obstruction from average increments

Fix any continuous input and $m\ge3$. Let $A_m$ be the set of irrational slopes for which **some** list of length $m$ has a nonzero absolutely continuous component. We show

$$
\dim_{\rm P} A_m\le\frac{2}{m-1}.
\tag{24.1}
$$

The estimate allows uncountably many choices of times. No bounds on the times are needed for this implication.

Write $U$ for the response in $\mathbb R^3\oplus\ell^2$. Both its norm and its speed along the flow are bounded uniformly in phase and ratio. Indeed $|b_j|\le 2^{-j}\|f\|_\infty/j$ and $|\dot b_j|\le 2^{1-j}\|f\|_\infty$. The combined transfer vector $v(\tau)$ has squared norm bounded by $C/(1+\tau^2)$, by [(4.3)](04-random.md#eq-rnd-v) and $\sum_j4^{-j}/(j^2+\tau^2)$. Put

$$
B_M(\lambda)=\sum_{p,q\in\mathbb Z}
\min\{1,q^2/M^2\}\|v(p+q\lambda)\|^2|\widehat f(p,q)|^2.
$$

For any finite $1/M$-separated set $\Lambda$, summing translates of the squared resolvent on the line as in [Section 3](03-bound.md#eq-band-cost) gives

$$
\sum_{\lambda\in\Lambda} B_M(\lambda)
 \le C\sum_{p,q}\min\{1,|q|/M\}|\widehat f(p,q)|^2=o(1).
\tag{24.2}
$$

In fact each $q\ne0$ contributes the factor $O(1+M/|q|)$ before multiplying by the squared increment cutoff. The limit follows by Parseval and dominated convergence, uniformly in the separated set.

Write $Z$ for the vector of $m$ readings. For $|u|\le2\pi/M$ the mean squared increment of $Z$ under vertical phase translation by $u$ is at most $C m B_M(\lambda)$, again by Parseval. The time translations preserve Haar area and do not change this bound. The flow speed of $Z$ is at most $C_f\sqrt m$.

Suppose the law of this list has an absolutely continuous submeasure of mass $\ge c>0$ with density bounded by $K<\infty$. Such a submeasure exists by truncating the density of any nonzero absolutely continuous component. In the coordinates $(t,r)\mapsto(t,r+\lambda t)$ partition the parameter square into $M$ equal intervals in $r$ and $\lceil 2\pi/h\rceil$ equal intervals in $t$, for $0<h<1$. Choose one independent uniform point in each rectangle and approximate $Z$ there by its value at that point. The expected integrated squared error is at most

$$
C_m(B_M(\lambda)+h^2).
$$

For the transverse contribution take two independent points in the same interval of width $2\pi/M$. For fixed first point the displacement has density at most $M/(2\pi)$ on $[-2\pi/M,2\pi/M]$. Dropping the same-interval restriction and then integrating the first point over the full parameter square gives the asserted bound. For the other contribution use the speed estimate at fixed $r$.

Some choice of representatives attains this bound. If $B_M\le h^2$, balls of radius $C_{m,c}h$ around them cover all but mass $c/2$ by Chebyshev's inequality, with constants allowed to depend on the input. Their union has volume at most $C'_{m,c}Mh^{m-1}$, yet must have volume at least $c/(2K)$. Choosing $h=\eta M^{-1/(m-1)}$ for a sufficiently small fixed $\eta>0$ gives a contradiction. Therefore

$$
B_M(\lambda)>\eta^2 M^{-2/(m-1)} .
$$

This holds uniformly for all slopes admitting any witness list with the given $c,K$. By (24.2) the number of $1/M$-separated such slopes in any bounded interval is $o(M^{2/(m-1)})$. Take upper box dimension on each fixed threshold set, then countable unions over $c=1/j$, $K=j$ and bounded intervals. The countable-cover description of packing dimension proves (24.1).

A nonzero absolutely continuous component persists under taking sublists, by integrating its density in the discarded coordinates. Thus condition 2 implies $E\subseteq\bigcap_{m\ge3} A_m$, proving necessity. This argument uses mass rather than the volume of the support. A singular measure can have a large support.

**Regularity refinement.** For $f\in C^\alpha$ with $0<\alpha<1/2$, the dyadic input energy at vertical frequencies of size $Q$ is $O(Q^{-2\alpha})$ by [Section 3](03-bound.md). Summing separately below and above $M$ gives $O(M^{-2\alpha})$ on the right of (24.2). Hence the bound in (24.1) improves to $2/(m-1)-2\alpha$ when nonnegative. At equality zero the fixed threshold sets on bounded intervals are finite, so $A_m$ is at most countable. When $\alpha>1/(m-1)$ there is no such slope by the elementary flow rectangle bound $1+1/\alpha$. In particular no positive global Hölder exponent works in condition 3.

### Three refinements of the obstruction

1. **General linear sensors.** Bound (24.1) also holds when the readings are replaced by any bounded linear map from $p$ snapshots of the combined state into $\mathbb R^m$. Both the increment and squared speed bounds acquire the factor $p\|L\|^2$ in place of $m$. Partition into countably many threshold sets also bounding $p$ and $\|L\|$. The necessity statement therefore includes the observations of Section 22.
2. **The endpoint $\alpha=1/2$, $m=3$.** In this case too, $A_3$ is at most countable. For any finite subset of one threshold set let $\delta>0$ denote a fixed separation. In the proof of (24.2) the resolvent sum now costs $O(1+1/(\delta|q|))$. Summing the dyadic $O(Q^{-1})$ band energies gives $C/M+O_\delta(M^{-2}\log M)$, with the first constant independent of the finite subset. Multiply by $M$ and take a limit. The bound $|\Lambda|\eta^2\le C$ makes each threshold set finite.
3. **Critical packing measure.** For continuous input, even $\mathcal P^{2/(m-1)}(A_m)=0$. Use disjoint intervals of radii $r_i\le\delta<1$ centered at $\lambda_i$ in a fixed threshold set, and $M_i=\lceil1/r_i\rceil$. For $q\ne0$, $a_i=|q|r_i$ and $\tau_i=p+q\lambda_i$,

$$
\frac{\min(1,a_i^2)}{1+\tau_i^2}
\le C\min(1,|q|\delta)\int_{\tau_i-a_i}^{\tau_i+a_i}\frac{du}{1+u^2}.
$$

Indeed restrict to the central subinterval of radius $\min(a_i,1)$. The integration intervals are disjoint for fixed $p,q$. Summing gives $\sum_i B_{M_i}(\lambda_i)=o(1)$ as $\delta\downarrow0$, uniformly over the packing by Parseval as before. This bounds a constant times $\sum_i r_i^{2/(m-1)}$ from above, proving zero packing premeasure on every threshold set. Countable subadditivity of packing measure finishes the claim.

## 24.2 · Building one input for the whole compact set

Assume $\dim_{\rm P}E=0$. For every integer $s\ge2$ cover $E$ by countably many compact subsets of upper box dimension $<1/(2s)$, using the countable-cover definition, intersection with $E$ and closure. Enumerate these together as $E_j$, retaining $\rho_j=1/s$ with each piece. Every $\lambda\in E$ belongs to pieces with arbitrarily small $\rho_j$.

For $n\ge3$ let $Q_n=4\cdot 2^n$ and set

$$
P_{jn}=\{p\in\mathbb Z:\min_{\lambda\in E_j}|p+Q_n\lambda|\le1/2\}.
$$

Then $|P_{jn}|\le C_j2^{n\rho_j/2}$. Choose constants $c_j>0$ so small that

$$
\sum_{j,n}(1+n)c_j 2^{-n\rho_j}|P_{jn}|<\infty .
\tag{24.3}
$$

With independent standard normals for the two real components of every $Z_{jn p k l}$, take

$$
\begin{aligned}
f(a,b)&=\cos b+\sum_{k=1}^4\cos(ka)\\
&\quad+\operatorname{Re}\sum_{j,n}\sum_{p\in P_{jn}}
\sum_{|k|,|l|\le n} c_j 2^{-n\rho_j}2^{-|k|-|l|}
 Z_{jn p k l}\,e^{i((p+k)a+(Q_n+4l)b)} .
\end{aligned}
\tag{24.4}
$$

Repeated frequencies carry independent labels. By (24.3) the sum of absolute coefficients even with weight $1+n$ is almost surely finite. Thus $f$ is continuous. All random vertical indices are positive multiples of four before taking real parts. Their size is comparable to $2^n$.

At any $\lambda\notin E$, high terms have $|p+k+(Q_n+4l)\lambda|\ge c_\lambda Q_n$ since $E$ is closed. Their differentiated transfer multipliers in either phase variable are uniformly bounded, also for the combined Hilbert space vector. The response and all its finite lists are $C^1$ there.

### A rectifiable dependence on the ratio

Fix a bounded ratio interval containing $E$ and a bounded range of sampling times. For any one coordinate with multiplier $v_i$, the ratio-dependent part of a translated output mode is

$$
v_i(\tau)e^{it\tau},\qquad \tau=p+k+(Q_n+4l)\lambda .
$$

Its total variation in $\lambda$, bounded by integrating the supremum of its derivative over the times, is $O(1+n)$. Indeed $|v_i'(\tau)|\le C_i/(1+\tau^2)$ and $|v_i(\tau)|\le C_i/(1+|\tau|)$. Changing variables to $\tau$ cancels the large frequency and the integration range lies in $[-C Q_n,C Q_n]$. This proves finite variation of the output family uniformly over phases and times for each realization satisfying (24.3) with its random factors.

For probability estimates we need **deterministic** nets. Use the event
$|Z_{jn p k l}|\le M(1+j+n)$ for every label, with $M$ a positive integer. Its union over $M$ has probability one by Gaussian tails and the bound $O_E((1+n)^2 2^n)$ on the label count per $j,n$. From the outset choose the $c_j$ small enough to make (24.3) converge also after multiplication by $1+j+n$. For each $M$, integrate the preceding derivative bounds with all coefficients replaced by these deterministic majorants. Their sum gives a finite nonatomic measure on the ratio interval. The change in every output on the event is bounded by the mass of the intervening interval, uniformly in phase and the specified times. Adding ordinary length to the measure, we can cover $E$ by at most $C_M/\eta$ classes of diameter $\eta$ in this metric, taking deterministic representatives in $E$. The same applies to each $E_j$. All output coordinates vary Lipschitz continuously in time on the event, by their equations.

This step avoids assuming that $E$ itself has small upper box dimension. It also explains why the raw drive is omitted from the list in this theorem. The transfer decay is used in the variation estimate.

## 24.3 · Enough independent directions for any clock

Fix an ordered list of $m$ coordinate labels $i_1,\ldots,i_m$. Restrict the times to $[-B,B]$ with separation at least $1/B$ between readings of the **same** coordinate. Here $B$ is a positive integer. The vector of transfer coefficients for one real frequency is

$$
V_{\mathbf t}(\tau)=(v_{i_u}(\tau)e^{it_u\tau})_{u=1}^m,
\qquad v_{b_j}(\tau)=\frac{2^{-j}}{j+i\tau}.
$$

These vectors span $\mathbb C^m$ on every open frequency interval. To see this, clear denominators in a linear relation and continue analytically in $s=i\tau$. We obtain a sum of polynomials times $e^{ts}$ at distinct times $t$. Divide by the fastest growing exponential and let real $s\to+\infty$. Its polynomial tends to zero and so vanishes. Repeat for all times. Within each time group, take residues of the original rational relation at the memory poles $-j$. None is a root of $D$. Indeed its three roots lie in $(-4,-3),(-3,-1),(-1,0)$ by the endpoint signs, and $D(-2)\ne0$. All memory coefficients vanish. The Chua numerators in (4.3) have distinct degrees zero, one and two, which finishes the argument.

For $\lambda\in E_j$ and $|\zeta|\le1/2$, the frequencies $\zeta+k+4l\lambda$ are dense on the line as $(k,l)$ ranges over $\mathbb Z^2$. Choose $m$ such offsets giving frequencies in $(1,2)$ with independent columns $V_{\mathbf t}$. Both the band condition and positive least singular value persist locally. Compactness in $\lambda,\zeta,\mathbf t$ gives a **finite menu** of choices with a uniform positive lower bound on the least singular value. This uses irrationality at every point of the compact set.

Fix $\rho_j<\gamma<1$. For nearby phases put $s=\Delta a$ and $r=\Delta b-\lambda s$. Let $Z_L$ be the vector of readings, and $\xi\in\mathbb R^m$. We claim that over the Gaussian coefficients

$$
\operatorname{Var}(\xi\cdot\Delta Z_L)
\ge c|\xi|^2\max(|s|,|r|^\gamma)^2 .
\tag{24.5}
$$

At any sufficiently large scale $n$, take $p$ nearest to $-Q_n\lambda$ and put $\zeta=p+Q_n\lambda$. Select the menu columns, all available in (24.4). Each contributes the squared modulus of its projection against $\xi$, times the squared amplitude and the squared chord

$$
|e^{i(\tau s+(Q_n+4l)r)}-1|^2,\qquad \tau=\zeta+k+4l\lambda .
$$

Independence lets us discard the other labels. If $|s|\ge|r|^\gamma$, use one fixed large $n$. The $r$ term is $o(|s|)$ uniformly and $1<\tau<2$, so every chord is bounded below by $c|s|$. Otherwise choose $n$ by $1\le Q_n|r|<2$. The chords are bounded away from zero and the amplitudes are at least $c_j'|r|^{\rho_j}\ge c_j'|r|^\gamma$. This proves (24.5), uniformly for the piece and time domain under consideration.


## 24.4 · One draw for all ratios, times and derivative orders

Divide the phase square into finitely many patches small enough for (24.5) on each. Sum the patch integrals using Cauchy–Schwarz. Within each patch take the expectation of the squared modulus of the Fourier integral by integrating over two phases. The Gaussian characteristic function and (24.5) bound the result by a constant times

$$
\int_{\mathbb R^2}e^{-c|\xi|^2(s^2+|r|^{2\gamma})}\,ds\,dr
\le C|\xi|^{-1-1/\gamma}.
$$

The shear has determinant one. In particular this bounds $\mathbb E|\widehat\mu_{\lambda,L}(\xi)|^2$ for the full law at each fixed set of parameters.

Fix a nonnegative derivative order $d$, choose an integer $P>m+d+1$, and work on dyadic shells $R\le|\xi|\le 2R$, $R\ge1$. At mesh $\eta=R^{-P}$ take the deterministic ratio net on $E_j$ from Section 24.2 for level $M$ and a time net with representatives in the allowed domain. There are at most $C_M R^{P(m+1)}$ pairs. Bounding the square of a maximum by the sum of squares gives

$$
\mathbb E\int_{\rm shell}|\xi|^d\max_{\rm net}|\widehat\mu_{\lambda,L}(\xi)|\,d\xi
\le C_M R^{m+d+(P(m+1)-1-1/\gamma)/2}.
$$

Choose $\gamma>0$ small enough to make this exponent negative, and apply the argument to **every** $j$ with $\rho_j<\gamma$. These pieces cover $E$. The expectations are unconditional because the nets were deterministic. For each piece the shell integrals sum almost surely. On the coefficient event of level $M$, passing from the nets to all parameters adds at most $C_M R^{m+d+1-P}$ per shell by the elementary Lipschitz bound for the exponential. This is summable too.

Intersect the probability-one statements over $M,j,m,B,d$ and the countably many label lists, then use the union of the coefficient events. For a single realization, Fourier inversion now gives a $C^d$ density for every required law for every $d$. Different pieces can be used at different orders because continuous versions of a density agree everywhere. Finally multiply the input by a sufficiently small positive constant as in Section 1. This preserves smooth densities and ranks and places the steady circuit strictly within the central strip.


## 24.5 · Every pair away from the set

At an irrational $\lambda\notin E$ take any two distinct readings $(i,t)$ and $(j,u)$. Their phase functions are $C^1$ with absolutely convergent differentiated series. Consider the Fourier coefficient of their Jacobian determinant at $(k,1)$ for $k=1,2,3,4$. The only contributing pair of modes is $(k,0),(0,1)$, in either order. Indeed the random vertical indices are multiples of four with absolute value at least four. The coefficient is a nonzero constant times

$$
k\det\begin{pmatrix}
v_i(k)e^{itk}&v_i(\lambda)e^{it\lambda}\\
v_j(k)e^{iuk}&v_j(\lambda)e^{iu\lambda}
\end{pmatrix}.
$$

No coordinate multiplier has a real zero. If $i=j$, vanishing for $k=1,2$ would give $e^{i(k-\lambda)(t-u)}=1$ for both $k$. Thus $t-u$ and $\lambda(t-u)$ would both be multiples of $2\pi$, impossible for distinct times.

For $i\ne j$, vanishing for all four $k$ forces $|v_i(k)/v_j(k)|^2$ to take the same value at all four. After clearing denominators the corresponding equation is polynomial in $k^2$ of degree at most three, hence an identity. Distinct Chua coordinates have different decay orders at infinity. Two memory coordinates have different denominators. Only $z$ against $b_j$ could remain. Comparing leading terms would require

$$
|D(i\tau)|^2=(\tau^2+j^2)
\left[(\tau^2+0.28)^2+2.12^2\tau^2\right].
$$

The constants give $j=4$. But the coefficients of $\tau^4$ are $23.6944$ and $21.0544$, respectively. This excludes the last case.

Thus the pair has rank two on a patch. Projection onto it gives a lower bound of two for every longer list. The $C^1$ upper bound gives equality for Hausdorff and both box dimensions. Condition 3 immediately implies condition 2.

### A single trace as a point in a function space

To see that condition 3 implies condition 4, let $X$ and $Y$ be any two traces of $x$ on $[0,1]$. Uniform boundedness and the common time Lipschitz bound give

$$
\|X-Y\|_\infty\le C_f\|X-Y\|_2^{2/3}
$$

by integrating near a maximum, on an interval of length proportional to the maximum difference where at least half the difference persists. Each trace has a unique continuous representative. On this compact trace space, evaluation at $m$ distinct times is therefore $2/3$-Hölder. The image of any full-measure Borel subset has full measure for the corresponding absolutely continuous law, so has dimension $m$. The original subset must have dimension at least $2m/3$ for every $m$. In fact any subset of positive probability suffices.

Conversely, fix $s>1$. Apply the rectangle approximation of Section 24.1 to the trace itself. Fubini gives the same mean square bound in $L^2[0,1]$ by integrating over observation time. If $B_M\le h^2$ for $h=M^{-1/(s-1)}$ infinitely often, select a subsequence $M_j\ge2^j$ with corresponding $h_j$. At level $j$, the $O(M_j/h_j)$ balls of radius $jh_j$ around the representatives miss at most $O(j^{-2})$ of the probability. Their limsup carries full measure by Borel–Cantelli. It has Hausdorff dimension at most $s$, since for every $u>s$ the sum $\sum_j j^u M_j h_j^{u-1}$ converges. This contradicts condition 4.

Thus $B_M>M^{-2/(s-1)}$ for all $M$ above a ratio-dependent threshold. Partition by integer threshold and apply (24.2) as before. We get $\dim_{\rm P}E\le 2/(s-1)$ for every $s>1$. This proves condition 1 and completes Theorem 24.1. ∎


## 24.6 · Two limits of the result

**Packing versus Hausdorff dimension.** Section 22 supplies a perfect example satisfying the criterion. For the opposite outcome take a binary expansion with alternating blocks of free digits and forced zeros, each new block longer than the square of the total length used so far. Translate the compact set by a constant avoiding all rational hits. Such a translation exists since the long zero blocks give Hausdorff dimension zero and countably many translates are still null. At the ends of the free blocks every cylinder has upper box dimension one by counting distinct binary prefixes. A countable cover by closed sets must contain a relative open piece in at least one member by Baire's theorem. Taking closures in the covering formula for packing dimension therefore gives packing dimension one. On this irrational Cantor set the requested laws are impossible.

**Bandwidth.** The analyticity construction in [Section 21](21-delays.md) has bounded temporal spectrum at a special slope. We cannot require bounded temporal spectrum of the input at two distinct irrational slopes here. At each such slope, the time mean against a single exponential recovers the corresponding torus Fourier coefficient by unique ergodicity. The Fourier support would have to lie in two nonparallel strips $|p+\lambda q|\le C_\lambda$. Their intersection contains finitely many lattice points. All reading maps would then be smooth in phase, ruling out absolute continuity in dimension three.

---

[← Finite experiments](23-records.md) · [Article contents](README.md) · [Prediction rates →](25-prediction.md)
