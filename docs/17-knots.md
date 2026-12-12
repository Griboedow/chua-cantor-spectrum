# 17. Choosing the knot by changing the frequency

[Article contents](README.md) · Section 17 of 19

Imagine turning a single dial through irrational ratios. In one interval the trajectory winds densely around the surface of an ordinary doughnut. In another the doughnut has a trefoil tied in it. Further along it has a figure-eight knot. All three surfaces have dimension two. Even their intrinsic topology is the same. Their placement in the three circuit coordinates distinguishes them.

<a id="thm-knot-program"></a>

### Theorem 17.1 · Any finite list of knots

Given any ordered list of tame knots $K_1,\ldots,K_m$ in $\mathbb R^3$, there is a single arbitrarily small real trigonometric-polynomial input in the third channel of [(1.1)](01-system.md#eq-chua) and there are disjoint open intervals $I_1<\cdots<I_m$ of positive ratios such that for each $\lambda\in I_j$ the response $U_\lambda$ embeds the phase torus smoothly. Its image is ambient isotopic to the boundary of a tubular neighborhood of $K_j$.

One can instead prescribe the distinct center ratios in advance, with arbitrarily small disjoint windows around them. In this version the phase map may cover the embedded surface a finite number of times.

For irrational ratios in either version each steady trajectory fills the corresponding surface densely. At rational ratios the surface describes the family over all initial phases. One trajectory is periodic. The theorem leaves the transitions between the windows unspecified.

Two facts make this possible. A scalar signal can draw a knot by tracing the triple of its value and first two derivatives. A small oscillating shift of time changes the **mean** of the signal at second order. We use that change to choose which strands cross, while keeping exactly the same mean for all targets. A thinner variation thickens each strand into a tube.

## 17.1 · A single tube

Write $Jx=(x,x',x'')^{\mathsf T}$ with primes denoting derivatives in $a$. For a function $X(a,r)$ use the same notation holding $r$ fixed. The physical response in the central region is an orientation-preserving linear image of the jet coordinates $(X,V,W)=(X,D_\lambda X,D_\lambda^2X)$. Indeed

$$
x=X,\quad y=(V+1.12X)/1.4,\quad
z=(W+1.12V)/1.4-X+y .
$$

The required scalar input is $D(D_\lambda)X/1.4$, with the cubic $D$ of [Section 1](01-system.md). We work in jet coordinates and scale the final input once.

[Vassiliev](https://www.pdmi.ras.ru/~arnsem/papers/vva-holon_knots.pdf) proved that every tame knot can be realized by a holonomic curve $Jx$. See also [Birman and Wrinkle](https://arxiv.org/abs/math/9810026) on holonomic closed braids. The sign convention $(-x,x',-x'')$ in the latter paper differs by a rotation. For the single-tube argument take $x$ smooth, with $Jx$ embedded and $x''$ having only simple zeros. The extra condition follows by a small generic perturbation. For example, adding $p\cos a+q\sin a$ gives a multiple zero of the second derivative only on a smooth parametrized curve in the $(p,q)$ plane.

**Frame lemma.** With $v=x'$ there are two smooth periodic functions, the row $F=(1,h)$, such that

$$
\det[Jv,JF]=v''h'-v'h''>0
\tag{17.1}
$$

everywhere. Here $JF$ has the two jet columns. The conclusion also holds for immersed $Jx$ under the same simple-zero assumption.

To see this, list the zeros $a_k$ of $v'$ and put

$$
h'(a)=v'(a)\sum_k c_k \cot((a-a_k)/2),\qquad c_k>0.
$$

The poles are removable in the product. Away from the zeros, the determinant is $-(v')^2$ times the derivative of the sum, hence positive. At a zero it tends to $2c_k v''(a_k)^2$. For periodicity choose the $c_k$ to make the integral of $h'$ zero. Integration by parts gives

$$
\int_{\mathbb T} v'(a)\cot((a-a_k)/2)\,da
=\tfrac12\int_{\mathbb T}(v(a)-v(a_k))\csc^2((a-a_k)/2)\,da .
$$

The right side has opposite signs at a global maximum and a global minimum, so strictly positive weights suffice.

Consequently $J(x+\epsilon F e(r))$, with $e(r)=(\cos r,\sin r)^{\mathsf T}$, is a thin embedded tube for all small $\epsilon>0$. The columns of $JF$ span a plane transverse to the core. Choosing $r=b-Na$ at integer ratio $N$ makes $D_N=\partial_a$ in these coordinates. Smooth approximation of the input by finite Fourier sums and small changes of ratio preserve the embedding and its ambient isotopy type, by compactness, openness of embeddings in $C^1$ and isotopy extension.

To get **several** tubes with one input, we cannot simply add these examples. Terms independent of $r$ survive at every ratio. The next steps construct different tubes with exactly the same average in $r$.

## 17.2 · One curve with a choice of crossings

We first construct a smooth periodic $x_*$ whose jet is an immersion with a finite collection of double points with distinct tangent lines in space. In the $(x,x')$ diagram each such point is an ordinary quadratic tangency of two branches with $x'\ne0$. At each tangency the two possible small resolutions in our construction give either no crossing or a pair of crossings of the same sign. The tangencies come in disjoint groups, one per target. Activating only group $j$ gives $K_j$. We give the construction to keep track of the independence of the groups.

**Braid words.** Represent the knots as closed braids on the same number $n\ge2$ of strands by Alexander's theorem and stabilization. Their permutations are $n$-cycles. By conjugating, arrange that the braids $\beta_j$ all have the permutation of the fixed positive word $P=\sigma_1\cdots\sigma_{n-1}$. Use the usual positive half twist $\Delta$ and central full twist $C=\Delta^2$. For the standard braid facts see [Birman and Brendle, *Braids: a survey*](https://arxiv.org/abs/math/0409205).

Every pure braid, in particular $\beta_j P^{-1}$, is a product of conjugates of $\sigma_i^{\pm 2}$. Indeed imposing $\sigma_i^2=1$ in the braid presentation gives the symmetric group. We can write

$$
\beta_j=C^{-L} Q_j P
$$

with the same $L\ge0$ for all $j$ and each $Q_j$ a product of conjugates of **positive** squares. Here is the elementary conversion.

- The word $W=(\sigma_1)(\sigma_2\sigma_1)\cdots(\sigma_{n-1}\cdots\sigma_1)$ for $\Delta$ equals its reversal up to commuting distant letters. The subword on each pair of adjacent indices is alternating and palindromic, so the orders of all noncommuting letters agree. Thus $C$ is represented by $W$ followed by its reversal. Peeling off the middle square repeatedly expresses $C$ as a product of conjugates of positive squares.
- All the generators are conjugate. By conjugating the whole factorization and using centrality we can start with any given conjugate $g$ of a positive square. Thus $g^{-1}=C^{-1}$ times a product of positive conjugate squares. Extra copies of $C$ equalize $L$.

Each factor $U\sigma_i^2U^{-1}$ in a $Q_j$ can be inserted as a positive word with a single optional pair, at the cost of a central power. In fact $C\sigma_i^{-1}$ is positive, since a positive word for $C$ contains $\sigma_i$ and can be cyclically permuted by centrality. Make $A=C^l U$ and $B=C^k U^{-1}$ positive by taking large enough $l,k$. The word $A[\sigma_i^2]B$ contributes $C^{l+k}$ when the pair is omitted, and $C^{l+k}U\sigma_i^2U^{-1}$ with the pair present. Concatenate all these words in group order, append $P$, and precede the result by $C^{-L-H}$ where $H$ is the sum of all the $l+k$. We have a negative sector followed by a positive sector. Keeping only the optional pairs assigned to $j$ gives $\beta_j$.

**Drawing the braid.** Use a parameter $t$ running through $n$ turns of a circle, with one strand on each turn. Give the strands smooth positive speeds $u(t)=1+\eta d(t)$, with $\eta>0$ small. The levels $d$ are fixed distinct constants near $0,\pi,2\pi$ on each half-turn, matched according to strand order. In disjoint small intervals of the appropriate sector exchange neighboring levels transversely for ordinary letters. For an optional pair let two neighboring levels touch quadratically and return to their original order. These profiles can be made with smooth cutoffs, using a local gap proportional to $(t-t_0)^2$ at a touch. All other levels stay apart. The total permutation is an $n$-cycle, so there is a single periodic parametrization.

Set $da=dt/u(t)$ and $x_*=\cos t$, rescaling the period of $a$ to $2\pi$ at the end. Before this constant rescaling,

$$
Jx_*=(\cos t,-u\sin t,-u^2\cos t-u\,u_t\sin t).
\tag{17.2}
$$

This is an immersion for small $\eta$, and $x_*''$ has simple zeros by closeness on each turn to the cosine model. At an ordinary crossing the third coordinate separates the strands. At a touch the jets coincide, with distinct third derivatives since the second derivatives of the speeds differ there and $\sin t\ne0$. There are no other multiple points. In particular at the ends of the half-turns the distinct speeds give distinct heights.

To read the braid after resolving the touches by either a positive gap or a transverse pair, deform the first coordinate in (17.2) to $(1+\tau(u-1))\cos t$, $0\le\tau\le1$, retaining the other coordinates. For $\tau>0$ the projected ellipses for different $u$ are strictly nested, so coincidences of the planar projection require equal $t$ modulo one turn and equal $u$. The height difference there is $-u\sin t$ times the difference of the slopes $u_t$. The parametrization stays immersive by smallness of $\eta$. At $\tau=1$ we have a closed braid in polar coordinates. The frame of increasing $t$, outward radius and increasing height is positively oriented. At a crossing the relative vector in the radius-height plane has angular derivative $1/(u\sin t)$ by the height difference formula. Thus the crossing sign is fixed on each open half-turn and reverses between the two. Place the negative and positive sectors accordingly, choosing the cyclic start as necessary. This fixes the handedness as well as the knot. The period rescaling acts by a positive diagonal map on jet coordinates.

**Size and sign of a resolution.** Near a touch use the first coordinate $X$ as a local parameter on both strands. Write $V_i(X)=x_*'(a_i(X))$ and order them so that the gap $g=V_1-V_2$ has a quadratic minimum zero at $X_0$. Under $x_*\mapsto x_*+\varepsilon h$ the first variation of $V$ at fixed $X$ is

$$
h'-\frac{x_*''}{x_*'}h .
$$

In particular for $h=x_*''$ the variation of the gap at $X_0$ is
$x_{*,1}'''-x_{*,2}'''=V_1(X_0)^2g''(X_0)>0$, by differentiating $x_*''=V V_X$. Thus adding a small positive multiple of $x_*''$ on both branches omits the pair. A negative multiple activates it.

For clarity, these local perturbations give precisely the same knot as resolving the speed profiles above. At fixed $X$ the gap in the speed construction is the signed speed difference times $-\sin t$ and a common positive period factor. The speed gaps can therefore be perturbed with either prescribed sign at each touch. Interpolating the resulting scalar functions with any other perturbation of the same first-variation signs preserves embedding for sufficiently small positive $\varepsilon$. Indeed the perturbed gap has a unique nearby critical point, with critical value bounded away from zero by $c\varepsilon$ uniformly during interpolation. Equality of both $V$ and $V V_X$ would require a double zero. Away from these pairs compactness and local immersion suffice.

We will also use a separation estimate. For these resolutions the distance between the two local jet arcs is at least $c'\varepsilon$. At equal $X$, $|g|+|g'|\ge c''\varepsilon$ for the perturbed gap, since its second derivative is bounded above and below by positive constants near the minimum. The same lower bound up to a constant holds for the distance in $(V,V V_X)$ since $|V|$ is bounded below. For unequal first coordinates, use the uniformly bounded derivatives of the graph and the first-coordinate difference.

## 17.3 · Moving the clock without collapsing the tube

Fix the singular curve $x_*$ of Section 17.2. Write $v=x_*'$, take $F$ from the frame lemma, set $N=JF$ and let $T$ denote the last two rows of $[Jv,N]^{-1}$. In particular $TN=I_2$. Choose disjoint small closed intervals around **each preimage** of every touch, all within $\{v\ne0\}$. Let $B_j$ be the union of the intervals assigned to group $j$. The $B_j$ are disjoint.

We use a small parameter $\delta>0$. In the estimates below $\lesssim_{\log}$ permits a fixed factor $C(1+|\log\delta|)^C$. Constants are uniform for the finite collection of groups. We use only finitely many derivatives.

For each group we need a smooth row $G=G_{j,\delta}(a)$ with two entries. It vanishes off the interior of $B_j$ and equals $(1,0)$ in fixed neighborhoods of its assigned preimages. It creates a time shift $\delta G e(r)$. Define

$$
P_G=\begin{pmatrix}0&0\\ v G_1' & v G_2'\\ 2v'G_1'+vG_1'' & 2v'G_2'+vG_2''\end{pmatrix},
\qquad M=T(P_G+\delta^2 N).
\tag{17.3}
$$

Here $G=(G_1,G_2)$. We choose $G$ and a positive weight $w$ so that

$$
\begin{gathered}
\delta^2\le w\le1,\qquad
|G|\lesssim_{\log}1,\qquad
|G^{(k)}|\lesssim_{\log} w\quad (1\le k\le 10),\\
|(\log w)'|\lesssim_{\log}1,\qquad
\det M\ge c w^2,\qquad \|M^{-1}\|\lesssim_{\log}1/w .
\tag{17.4}
\end{gathered}
$$

Where $G$ is prescribed constant, take $w=\delta^2$ and $M=\delta^2 I_2$. It remains to construct each transition, from zero to $(1,0)$ or back, in a fixed interval on which $v\ne0$.

**Transition construction.** Set $H=G+\delta^2 F/v$. Column subtraction gives

$$
\det[Jv,N]\det M
=\det[Jv,J(vH)]
=v^3\det\begin{pmatrix}H'\\H''\end{pmatrix}.
$$

Thus it suffices to prescribe a nonzero $H'$ whose direction rotates strictly in the sign of $v$. The row $b_0=(F/v)'$ already does this by (17.1). On the transition interval take a smooth angle lift of $b_0$ and add a monotone smooth step of several full turns in the same direction. Put all the added turns in the middle third. The resulting unit direction $d$ agrees with $b_0/|b_0|$ near both ends. Its angular speed is bounded away from zero.

With $\rho$ smooth, equal to one on the middle third, zero near the ends and in $[0,1]$, put $w=\delta^{2(1-\rho)}$. Start with $H'=w |b_0|d$. This agrees with $\delta^2 b_0$ at the ends. To impose the exact integral of $G'=H'-\delta^2 b_0$, increase the speed on three small disjoint subintervals in the middle third. Choose nonnegative fixed smooth bumps there such that the three integrals of bump times $d$ point approximately $120$ degrees apart. Their positive cone is the entire plane. The correction needed is bounded, so the three nonnegative multipliers can be chosen uniformly bounded, by solving in one of the three two-vector cones. Integrating this derivative from the prescribed left value gives the required constants near both ends. The speed is bounded below by $cw$ and its derivatives have the bounds in (17.4), since derivatives of $w$ cost only powers of $1+|\log\delta|$. The determinant of the last display uses speed squared times angular speed. This proves (17.4) including the inverse estimate by the two-by-two formula.

## 17.4 · Several different tubes with one mean

Set

$$
x_0=x_*+\tfrac18\delta^2 x_*'',\qquad
Y_j=x_0-\tfrac14\delta^2 |G_{j,\delta}|^2 x_*'' .
$$

At every assigned touch $Y_j=x_*-\delta^2 x_*''/8$ on both branches. All other touches have the opposite sign. Thus $JY_j$ is a core of type $K_j$, with separation at least $c\delta^2$ near the former double points. The perturbation tends to zero in $C^4$ everywhere, and is exactly the stated fixed profile near each touch, so the local sign argument of Section 17.2 applies.

Suppress $j$ for the moment. Define

$$
\begin{aligned}
A(a,r)&=a+\delta G(a)e(r),\\
X(a,r)&=Y(A(a,r))+\delta^3 F(a)e(r)+m(a),\\
m(a)&=x_0(a)-\frac1{2\pi}\int_0^{2\pi}Y(A(a,r))\,dr .
\end{aligned}
\tag{17.5}
$$

The mean is exactly $x_0$. Taylor expansion gives $\|m\|_{C^4}\lesssim_{\log}\delta^4$. Indeed the odd terms integrate to zero, the quadratic term averages to $\delta^2 |G|^2Y''/4$ and $Y''-x_*''$ is $O(\delta^2)$ up to logarithmic factors in $C^4$. The same Taylor estimate after differentiation uses (17.4). Outside $B_j$ one has simply $X=x_0+\delta^3 Fe$.

We verify that the thin tubes survive the errors from the other groups. A small uniform error alone would not ensure an embedding.

**Perturbation lemma.** Let $E(a,r)$ be a smooth three-vector with the following pointwise bounds, using the same fixed logarithmic convention,

$$
\begin{aligned}
|E|+|E_r|&\lesssim_{\log}\delta^5,\\
|E_a|&\lesssim_{\log}\delta\quad\text{everywhere},\\
|E_a|&\lesssim_{\log}\delta^3\quad\text{on }B_j .
\end{aligned}
\tag{17.6}
$$

For sufficiently small $\delta$ the map $JX+E$ is a smoothly embedded torus of core type $K_j$.

**Proof.** Write $C_Y=JY$. Near each branch use coordinates

$$
\Psi(s,y)=C_Y(s)+N(s)y,\qquad y\in\mathbb R^2.
$$

These have uniform local inverse bounds through second order by (17.1), compactness and $Y\to x_*$ in $C^4$. The neighborhoods in parameter space can have a fixed small radius even as two distant branches approach each other. Throughout, take the local inverse with $s$ close to $a$.

The chain rule gives the expansion

$$
JX+E=C_Y(A)+\delta(P_G(a)+\delta^2 N(a))e(r)+R+E,
\qquad
|R|+|R_r|+|R_a|\lesssim_{\log}\delta^2 w(a).
\tag{17.7}
$$

Indeed the two extra rows in $J(Y(A))-C_Y(A)$ are
$\delta Y'(A) G'e$ and
$2\delta Y''(A)G'e+\delta Y'(A)G''e+\delta^2Y''(A)(G'e)^2$.
Replacing $Y'(A),Y''(A)$ by $v(a),v'(a)$ costs the stated error, also after one derivative. The mean correction is absorbed since $w\ge\delta^2$.

Let $(s,y)=\Psi^{-1}(JX+E)$. Equation (17.7) and the uniform inverse bounds give

$$
|s-A|+|y|\lesssim_{\log}\delta w(a),\qquad
|s_a-1|+|s_r|\lesssim_{\log}\delta .
$$

For $a\notin B_j$, $|s_r|\lesssim_{\log}\delta^3$ since $G=0$ locally and only the thin term and $E_r$ vary with $r$. The coordinate $a\mapsto s$ is a circle diffeomorphism at fixed $r$, as it is close to the identity with positive derivative. Write $a=a(s,r)$. Thus $|a_r|$ obeys the corresponding bounds on $|s_r|$. In particular at fixed $s$,

$$
|\partial_r E(a(s,r),r)|
\le |E_r|+|E_a||a_r|\lesssim_{\log}\delta^4 .
\tag{17.8}
$$

This is where disjoint supports will matter. The larger allowed $a$ derivative occurs only where the time shift vanishes.

In the $(s,r)$ variables we obtain

$$
y(s,r)=\delta M(s)e(r)+R_1(s,r),\qquad
|R_1|+|\partial_rR_1|\lesssim_{\log}\delta^2 w(s).
\tag{17.9}
$$

Here are details of the estimate. The weights at $s,a,A$ are comparable by the logarithmic derivative bound and $|s-a|\lesssim_{\log}\delta$. At fixed $s$, the displacement from $C_Y(A)$ in (17.7) and its $r$ derivative are bounded by $\delta w(s)$ up to logarithms, using (17.8). Taylor expansion of the transverse component of $\Psi^{-1}$ there has linear part given by the last two rows of $[JY'(A),N(A)]^{-1}$. These differ from $T(s)$ by $O(\delta)$ up to logarithms in value and $r$ derivative, since $|\partial_r A(a(s,r),r)|\lesssim_{\log}\delta$. The quadratic remainder is bounded in value and $r$ derivative by $O((\delta w(s))^2)$ up to logarithms, using the uniform smooth inverse bounds (also through order three by the $C^5$ bounds on $Y$). Replacing $P_G(a)+\delta^2N(a)$ by its value at $s$ costs at most $\delta w(s)$ up to logarithms before the outside factor $\delta$, by (17.4). This proves (17.9).

After multiplication by $(\delta M(s))^{-1}$ the cross-section is $C^1$ close to $e(r)$ uniformly in $s$. It is embedded, with nonzero derivative. Thus the whole surface embeds locally over the core parameter, including injectivity for two sufficiently close values of $s$ by the uniform coordinate charts. Distant parameter values can approach each other only near the former double points of $Jx_*$. There the widths are at most $\delta^3$ up to logarithms, whereas the separation is at least $c\delta^2$. This proves global injectivity.

Finally interpolate $R_1$ to zero in (17.9). The same estimates hold throughout. The resulting transverse ellipses bound a disk bundle embedded by the same separation argument, with zero section $C_Y$. It is a tubular neighborhood, so isotopy extension proves the lemma.

## 17.5 · Selecting the tube by the frequency ratio

Restore the group indices. Form the scalar functions

$$
f_0(a)=\frac{D(\partial_a)x_0(a)}{1.4},\qquad
f_j(a,r)=\frac{D(\partial_a)(X_j(a,r)-x_0(a))}{1.4}.
$$

Every $f_j$ with $j\ge1$ has zero mean in $r$. Its size is at most $\delta$ up to logarithms globally, and at most $C\delta^3$ outside $B_j$ by (17.5). For distinct positive integers $n_j$ consider the single smooth drive

$$
f(a,b)=f_0(a)+\sum_{j=1}^m f_j(a,b-n_j a).
\tag{17.10}
$$

At $\lambda=n_i$ use $(a,r)=(a,b-n_i a)$. The background and the $i$-th term give exactly $JX_i$. We show that the other terms together satisfy (17.6) when the integer separations are large enough.

For a mode $\exp(i(pa+qr))$ of $f_j$ before shearing, its temporal frequency at this ratio is $\tau=p+q(n_i-n_j)$ and its jet multiplier is

$$
L(\tau)=\frac{1.4}{D(i\tau)}
\begin{pmatrix}1\\ i\tau\\ (i\tau)^2\end{pmatrix}.
$$

There are no $q=0$ terms. For $j\ne i$, each such $|\tau|$ tends to infinity as the separations tend to infinity. Both $L$ and $i\tau L$ are bounded, with $L\to0$ and $i\tau L\to1.4e_3$. For fixed $\delta$, smoothness gives absolute summability of the coefficients even with weight $1+|q|$. Dominated convergence therefore gives uniform bounds for the total error $E$,

$$
\begin{aligned}
\|E\|_\infty+\|E_r\|_\infty&\longrightarrow0,\\
\left\|E_a-1.4 e_3\sum_{j\ne i}f_j(a,r+(n_i-n_j)a)\right\|_\infty
&\longrightarrow0 .
\end{aligned}
$$

Take the displayed errors below $\delta^5$. On $B_i$ all $j\ne i$ have size $O(\delta^3)$ by disjointness. Elsewhere the global size suffices. This proves (17.6), including the derivative that does **not** go to zero. The perturbation lemma gives all the target embeddings simultaneously.

Now fix these integers in increasing order. Approximate the smooth drive in $C^1$ by a real trigonometric polynomial. The integral [(1.3)](01-system.md#eq-response) is bounded on $C^1$ uniformly in ratio, so approximation preserves the finitely many embeddings and their isotopy types. For a finite polynomial the response varies smoothly with ratio. This gives open disjoint windows about the integers. Scale by a common positive constant to ensure the central-region condition of [Section 1](01-system.md), with arbitrary additional smallness. This proves the first assertion.

**Prescribed ratios.** Let $\lambda_i$ be any distinct real numbers. There are integers $M\to\infty$ and $n_i$ of either sign with $\max_i|M\lambda_i-n_i|\to0$ by simultaneous approximation, or by common multiples in the rational case. Necessarily $\min_{i\ne j}|n_i-n_j|\to\infty$ when $m>1$. Use (17.10) with these integers, evaluated first at the effective ratios $n_i+s_i=M\lambda_i$.

The proof above is uniform for this sequence. In the $(a,r)$ coordinates the $i$-th term now has jet multiplier $L(p+qs_i)$ and converges in $C^1$ to its intended response for fixed $\delta$, by smoothness of $f_i$ and dominated convergence. For another group $j$ the multiplier is $L(\tau+qs_i)$, and the $a$ derivative at fixed $r$ multiplies it by $i\tau$. The limit of this product for each fixed mode is again $1.4 e_3$. For $|s_i|\le1$ it is bounded by $C(1+|q|)$, by writing $\tau=(\tau+qs_i)-qs_i$. Thus all the residual errors are below $\delta^5$ for sufficiently large $M$. The background is unchanged. Choose one such $M$, approximate by a polynomial as above, and replace $b$ by $Mb$ in that polynomial. At ratio $\lambda$ the phase image is exactly the former one at ratio $M\lambda$ by (1.3), with the second circle covered $M$ times. This proves the second assertion.

## 17.6 · A finite input has a finite topological repertoire

<a id="prop-finite-types"></a>

**Proposition 17.2.** For any fixed trigonometric polynomial in the central response model the real ratio axis admits a finite partition into points and intervals on each of which $S_\lambda$ has constant ambient topological isotopy type.

Represent the two phase circles by two pairs of real coordinates on unit circles. Each Fourier mode is then polynomial in those coordinates, and each component of the response has coefficients rational in $\lambda$ without real poles, by the multiplier above. Projection of the graph shows that
$\{(\lambda,u):u\in S_\lambda\}$ is semialgebraic. Apply [Hardt's semialgebraic triviality theorem, in the compatible form of Coste's Theorem 4.1](https://perso.univ-rennes1.fr/michel.coste/polyens/SAG.pdf) to the ambient projection $\mathbb R\times\mathbb R^3\to\mathbb R$ with this distinguished subset. Refine the finite partition into connected pieces. Along each interval the ambient fiber homeomorphisms from the trivialization, normalized by the inverse at the starting ratio, give an ambient isotopy carrying one image to the next.

Thus no fixed finite input in this model cycles through infinitely many distinct knot types. The length of a prescribed finite list is unrestricted if we are free to choose the input. The construction proves existence. It gives no practical bound on the number of Fourier modes or the detectable tube thickness.

## 17.7 · Knots and a solid Cantor set in the same experiment

<a id="cor-knot-solid"></a>

**Corollary 17.3.** Under the hypotheses of [Theorem 14.1](14-interior.md#thm-solid), the **same** $C^\alpha$ input can realize all its conclusions and any prescribed finite list of knotted tori on disjoint open intervals outside $E$. In particular the set of irrational slopes giving a solid can have the maximum dimension $1-2\alpha$, while the same experiment also realizes a trefoil, a figure-eight and an unknotted tube. Here the surfaces on the intervals are $C^1$. The same combination works under the logarithmic covering condition of [Theorem 19.1](19-critical.md#thm-joint-critical), with joint continuity of the densities on the entire critical set.

**Proof.** In the first construction of Theorem 17.1 take the integers above $\max E+1$, and retain small compact intervals with nonempty interior about them, disjoint from $E$. Write $g$ for the resulting polynomial **before** final scaling. We can ensure that on each of finitely many short intervals in $a$ a fixed signed component of the physical velocity is bounded below by a positive constant, uniformly in $b$ and in all real ratios. Indeed the background $f_0$ gives, up to the fixed invertible linear change, the derivative of $Jx_0$, uniformly close to the regular tangent of $Jx_*$. The remaining terms in (17.10) have total supremum tending to zero with $\delta$. Their velocity contribution is bounded by a constant times that supremum by (1.3) and the response equation. The polynomial approximation can preserve this margin. Choose the orthonormal basis with all third components nonzero as in Section 14.1.

To retain rank away from $E$, bound the absolute indices of both coordinates in $g$ by an integer $B\ge1$. Add arbitrarily small multiples of $\cos(Pa),\cos(2Pa),\cos b$ with $P>4B$, making all three resulting coefficients nonzero. Call the result $\tilde g$. The velocity margin and the embeddings persist, uniformly on the retained intervals by compactness.

Now use a large constant multiple of $\tilde g$ in place of the three deterministic terms of (14.1). Replace every vertical frequency $4l$ in the random construction, including its resonant grid, by $D_0l$ for a fixed integer $D_0>2B+4$. The rank argument at the Fourier indices $(P,1),(2P,1)$ is unchanged. No pair involving a random mode can give vertical index one. Among the deterministic modes only the indicated horizontal mode paired with $(0,1)$ can contribute at each of these indices, by $P>4B$. Use the index whose horizontal frequency differs from $\lambda$.

The changes in the estimates of Section 14 are limited to constants. In the displacement argument take the transverse intervals of length less than $1/D_0$, a bump of width $\delta/D_0$ for separation $\delta$, and period $2\pi/D_0$. The coefficient estimate $C_{N,D_0}\delta(1+l\delta)^{-N}$ and cost (14.3) follow as before. Bounds for the Gaussian blocks, the cutoff and the conditional estimates are unchanged up to fixed factors. On the enlarged support of the cutoff the velocity margin of the deterministic part supplies the monotone coordinates once its multiplier is large.

For the version using Section 19, the replacement $4l\mapsto D_0l$ costs only a fixed factor in the resonant counts and in the periodized bump bound, independently of the moment order. The rescaled bump still has coefficients bounded by $C_{D_0}s(1+ls)^{-4}$ for separation $s$. This preserves (19.4) including the polynomial dependence on evaluation time. The number of rectangles changes by a fixed factor, absorbed into $C^m$ at moment order $m$. The deterministic mean supplies the same velocity margin and drops out of all the Gaussian displacements.

Finally the random part of the response has almost surely finite $C^1$ norm uniformly on the finitely many retained intervals by Section 14.1. Under the fixed weighted law used in the corresponding density proof a finite bound on this norm holds with positive probability. Choose the deterministic multiplier large enough also to preserve the embeddings on that event, using uniform $C^1$ openness for the compact families. The simultaneous density conclusion holds with full weighted probability for this fixed multiplier, so one realization satisfies both requirements. Scale once into the central regime. ∎

---

[← Two sinusoids](16-two-tones.md) · [Article contents](README.md) · [Collapse to a curve →](18-rigidity.md)
