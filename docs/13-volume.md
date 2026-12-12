# 13. When can two clocks fill a volume?

[Article contents](README.md) · Section 13 of 25

Let $\sigma$ be normalized Haar area on the phase torus. For the [steady response](01-system.md#eq-response) write

$$
\mu_\lambda=(U_\lambda)_*\sigma,\qquad
S_\lambda=\operatorname{supp}\mu_\lambda=U_\lambda(\mathbb T^2),\qquad
V(f)=\{\lambda:\mathcal L^3(S_\lambda)>0\}.
$$

The support identity follows from continuity and full support of $\sigma$. For irrational $\lambda$, $\mu_\lambda$ is the time distribution and $S_\lambda$ is the trajectory closure. For rational $\lambda$ we keep all initial phases in these definitions. Each individual trajectory then has zero volume.

There are three distinct questions. Does the image have dimension three? Does it have positive volume? Does it contain an open ball? At the critical exponent $1/2$ we classify the sets of slopes giving positive volume and those giving an open ball. Below that exponent we give a direct Fourier construction of continuous densities, which imply open balls. All examples can be scaled into the central branch of [(1.1)](01-system.md#eq-chua).

## 13.1 · Bounds for a single forcing

<a id="thm-volume-bound"></a>

### Theorem 13.1 · Full dimension and positive volume

For $f\in C^\alpha(\mathbb T^2)$ with $1/2<\alpha\le1$, every phase image has upper box dimension strictly below three. For $0<\alpha\le1/2$,

$$
\begin{aligned}
\dim_{\rm H}\{\lambda:\overline{\dim}_{\rm B}S_\lambda=3\}&\le 1-2\alpha,\\
\dim_{\rm P}\{\lambda:\underline{\dim}_{\rm B}S_\lambda=3\}&\le 1-2\alpha.
\end{aligned}
\tag{13.1}
$$

In particular both bounds apply to $V(f)$. At $\alpha=1/2$ the set $V(f)$ is at most countable, and no $\mu_\lambda$ has a continuous density on $\mathbb R^3$.

**Proof.** The flow rectangles of [Section 1](01-system.md) give the first assertion. Work on a bounded slope interval. The dyadic band energies $A_L(\lambda)$ of [Section 3](03-bound.md) obey [(3.3)](03-bound.md#eq-band-cost) throughout $0<\alpha<1$. Its proof uses the $\alpha$-Hölder translation bound and the square summability of the separated resolvent values.

For any $1/2<s<1$, finiteness of $\sum_L L^{2s}A_L(\lambda)$ implies $\overline{\dim}_{\rm B}S_\lambda\le1+1/s<3$ by the transverse variation and flow strip argument of Section 3. The exponent in that argument is $s$, independent of $\alpha$. Thus upper box dimension three forces $L^{2s}A_L(\lambda)\ge j^{-2}$ for infinitely many $L=2^j$. By [(3.3)](03-bound.md#eq-band-cost) with $M=L$, at most $Cj^2 L^{2s-2\alpha}$ intervals of radius $1/L$ cover the slopes satisfying this inequality at level $j$. Their total $p$-cost over all $j$ is finite for $p>2s-2\alpha$. Let $s\downarrow1/2$ to obtain the Hausdorff bound.

For packing dimension, put $\varepsilon=M^{-\alpha}$ with $M$ dyadic. Fejér approximation in the second coordinate and the curve length bound from Section 3 give

$$
N_{C\varepsilon}(S_\lambda)\le C\varepsilon^{-2}
\left(1+\left(\sum_{L\le M}L^2 A_L(\lambda)\right)^{1/2}\right).
\tag{13.2}
$$

Indeed the approximation error is $O(\varepsilon)$ for all $0<\alpha<1$, and the derivative in the flow direction stays uniformly bounded. Fix $2<a\le3$, $c>0$ and $M_0$. Consider slopes for which $N_{C\varepsilon}(S_\lambda)\ge c\varepsilon^{-a}$ for every dyadic $M\ge M_0$. For any $1/M$-separated subset $\Lambda$ of them, [(13.2)](13-volume.md#thm-volume-bound) and [(3.3)](03-bound.md#eq-band-cost) yield, for large $M$,

$$
|\Lambda|\, c' M^{2\alpha(a-2)}
\le \sum_{\lambda\in\Lambda}\sum_{L\le M} L^2 A_L(\lambda)
\le C M\sum_{L\le M}L^{1-2\alpha}.
$$

For $\alpha<1/2$ the right side is $O(M^{2-2\alpha})$ and for $\alpha=1/2$ it is $O(M\log M)$. This gives upper box dimension at most $2-2\alpha(a-1)$ for each fixed threshold set. For $a<3$ a countable union over $M_0$ with $c=1$ covers every slope giving lower box dimension three. Countable stability of packing dimension and $a\uparrow3$ give the second bound.

At $\alpha=1/2$, $a=3$, the energy lower bound per slope is $c'M$. The part with $L\le\kappa M$ is at most $C\kappa M$ by $A_L\le C/L$. Choose $\kappa>0$ so that this costs at most half the lower bound. Only a fixed number of dyadic bands remain, each costing at most $CM$ after summing over $\Lambda$. Hence $|\Lambda|$ is uniformly bounded as $M\to\infty$, and each fixed threshold set is finite. Positive volume implies $N_{C\varepsilon}\ge c\varepsilon^{-3}$ for some $c>0$ by the volume of a ball. Taking the union over $c=1/j$, $M_0$ and bounded intervals proves countability.

Finally, at $\alpha=1/2$ there is $c>0$ such that $\mu_\lambda(B(x,r))\ge c r^3$ for all $x\in S_\lambda$ and all sufficiently small $r$. Around a preimage of $x$ use a flow rectangle of sides $c_1 r$ along the flow and $c_1 r^2$ vertically. For small fixed $c_1$ it maps inside the ball by the flow and Hölder bounds. It has phase area comparable to $r^3$ since the shear has determinant one and the chart is locally injective. A continuous density would therefore be bounded below by a positive constant throughout the support by taking shrinking ball averages. It would also vanish on the boundary of this nonempty compact support by continuity from outside. This is impossible. ∎

## 13.2 · The critical exponent

<a id="thm-volume-countable"></a>

### Theorem 13.2 · Every countable set occurs

For every at most countable $\Lambda\subset\mathbb R$ there is an arbitrarily small scalar $f\in C^{1/2}(\mathbb T^2)$ with

$$
\{\lambda:\operatorname{int} S_\lambda\ne\varnothing\}=V(f)=\Lambda.
$$

The set can be dense. At every selected slope **the entire measure** $\mu_\lambda$ is absolutely continuous, and it dominates a positive constant times volume restricted to $S_\lambda$. The image is the closure of its interior. Outside $\overline\Lambda$ the response map is $C^1$ with rank two somewhere.

The main difficulty is that at a selected slope the signals designed for the other slopes produce an extra smooth term. Small displacements of the pieces of a usual Hilbert curve could leave gaps. We enlarge its squares slightly at each subdivision to absorb these displacements. Overlapping Hilbert squares and varying their sizes between levels appear in [Antunović, Peres and Vermesi, Sections 2–3](https://arxiv.org/abs/1003.0228) for perturbations by Brownian motion. Here the perturbations are $C^1$. Summable enlargements retain the exponent $1/2$, and a recursive treatment of the joining paths will give absolute continuity. [Section 15](15-twins.md#thm-twin) gives a different single-slope example with an additional constraint on the spectrum.

### A filling curve stable under Lipschitz perturbations

Begin with $[0,1]$ as the time interval and the unit square as the spatial square. Mark its bottom left and bottom right corners as entry and exit. At level $n$ every active time interval $J$ has length $\ell_n$ and a marked square $Q_J$ of side $a_n$. Set

$$
m_n=3^{-n}/200,\quad g_n=100m_n^2,\quad
\ell_0=a_0=1,\quad
\ell_{n+1}=(\ell_n-5g_n)/4,\quad
a_{n+1}=a_n/2+2m_n .
$$

Indeed $4^n\ell_n=1-5\sum_{l<n}4^lg_l\ge0.97$, and $2^n a_n$ stays bounded by summing $2^{l+2}m_l$. Place four closed child intervals of length $\ell_{n+1}$ in $J$, leaving five gaps each of length $g_n$, including the two ends of $J$.

Use the Hilbert ordering of the four ordinary quarters of $Q_J$. In coordinates sending the unit square to $Q_J$ and the bottom corners to the marked entry and exit, use the four similarities

$$
R_0(x,y)=(y,x)/2,\quad R_1(x,y)=(x,1+y)/2,\quad
R_2(x,y)=(1+x,1+y)/2,\quad R_3(x,y)=(2-y,1-x)/2.
$$

The images of the two bottom corners mark the start and end of each quarter. These match at the three joins and agree with the parent markings at the two ends. Now enlarge **each** quarter by $m_n$ on each of its four sides, keeping its center and moving the marked corners accordingly. These are the four child squares. They may extend beyond the parent. Join successive endpoints by linear paths on the five gaps, including the paths from the parent entry and to the parent exit. Their lengths are $\sqrt2\,m_n$ on the two ends and $2m_n$ on the three inner gaps, by the marked corners above.

This first construction gives a continuous path $K^0$ on $[0,1]$. At a finite stage use straight segments on the active intervals. Successive approximants differ by $O(2^{-n})$ in the uniform norm, so they converge uniformly. On each level-$n$ active interval the limiting image has diameter $O(2^{-n})$ and lies within $O(2^{-n})$ of every point of the corresponding square, by the same tail bound.

**Filling the gaps.** Let $C$ be the intersection over $n$ of the unions of the active intervals. It has length $\lim_n4^n\ell_n\ge0.97$. The complement consists up to endpoints of the joining gaps just constructed. For a continuous path $P$ with the original endpoints, define $TP$ to agree with $K^0$ on $C$ and to traverse a similarity copy of $P$ on each joining gap, rescaling time linearly and matching the two marked endpoints there. The gap paths remain continuous at accumulation points since their diameters tend to zero. This operator contracts uniform distances by at most $2m_0$. Write $K=(K_1,K_2)$ for its fixed point.

We check $1/2$-Hölder continuity. On a level-$n$ active interval every value of $TP$ is within $O(2^{-n})$ of every point of the corresponding square, uniformly for $P$ in a bounded set. Indeed the change from $K^0$ on all descendant gaps is at most $2m_n(\|P\|_\infty+1)$. For a time increment $h$ with $4^{-n-1}<h\le4^{-n}$, the time segment meets only a bounded number of level-$n$ active intervals by their lengths. It meets at most two partial gaps from earlier levels, each costing at most $[P]_{1/2}\sqrt h/5$ since $2m_l/\sqrt{g_l}=1/5$. At each earlier level $l<n$ only a bounded number of its gaps can be crossed, since the containing level-$l$ active intervals have length $\ge0.97\,4^{-l}$. Full gaps have $g_l\le h$, so their total endpoint displacement is at most $C'\sum_{l:g_l\le h}m_l=O(\sqrt h)$. Thus $[TP]_{1/2}\le C''+(2/5)[P]_{1/2}$ uniformly for bounded $P$. Iterating from a straight path, the iterates are uniformly bounded by contraction. Passing to the uniform limit proves the desired regularity.

Almost every parameter belongs to $C$ in the original construction or to its counterpart in one of the countably many rescaled copies. Indeed the total length in gaps after $k$ repetitions is $(1-|C|)^k$. Each fixed copy has positive time and spatial scale. Within it the active lengths, square sides and margins are fixed positive multiples of $\ell_n,a_n,m_n$, respectively.

**Filling lemma.** Let $r_*$ belong to the intersection of all the unions of active intervals, for example along the leftmost chain. Such a point lies in $(0,1)$. Let $A(r)$ be an invertible real $2\times2$ matrix and $c(r)$ a vector, both Lipschitz on a compact neighborhood of $r_*$. For each active interval $J$ in the neighborhood write $r_J$ for its midpoint and $F_J(x)=A(r_J)x+c(r_J)$. Then for all sufficiently deep $J$,

$$
F_J(Q_J)\subset\{A(r)K(r)+c(r):r\in J\}.
$$

The depth threshold is uniform for families with uniform Lipschitz bounds and uniformly bounded inverse matrices.

**Proof.** The squares all stay bounded by the summable enlargements. If $x\in Q_J$ belongs to the ordinary quarter corresponding to a child $J'$, then

$$
|F_{J'}^{-1}(F_J(x))-x|\le C\ell_n\le C4^{-n}<m_n
$$

for all large $n$. Therefore $F_J(x)\in F_{J'}(Q_{J'})$ by the enlargement. Starting with any target in $F_J(Q_J)$, choose a nested chain of child intervals whose transformed squares contain that target. The intervals shrink to one point $r$. The maximum distance from a point of the successive untransformed squares to $K(r)$ tends to zero by the tail estimate. Continuity gives the claimed image point. ∎

### From a planar path to a three-dimensional density

Suppose $H(r)$ is a copy of $K$, allowing a spatial similarity and an affine change of parameter in either direction. On a bounded open rectangle in $(t,r)$ let

$$
F(t,r)=P(t,r,H(r)),\qquad P\in C^1,\qquad
\det \partial_{(t,u)}P(t,r,H(r))\ne0 \quad\text{almost everywhere},
$$

where $u\in\mathbb R^2$ is the third argument and $P$ takes values in $\mathbb R^3$. Assume $P$ is defined in a neighborhood of the graph. Then the image of area under $F$ is absolutely continuous with respect to volume, and every nonempty open subrectangle has image containing an open ball.

**Proof.** On each compact subrectangle we have the upper bound

$$
\mathcal L^{3,*}(F(A))\le C \mathcal L^2(A)
$$

for measurable subsets $A$, where the star denotes outer measure. Indeed divide recursively into rectangles by bisecting the $t$ side and dividing the $r$ side into fourths. Their image diameters cubed are at most a constant times their areas, by the Lipschitz bound in $t$ and $1/2$-Hölder bound in $r$. Cover $A$ by a relatively open set of arbitrarily close area, then cover that open set by the maximal subdivision rectangles contained in it, which have disjoint interiors. Summing proves the bound.

At any point with nonzero determinant the map $(r,t,u)\mapsto(r,P(t,r,u))$ is a local $C^1$ diffeomorphism. Work in a small parameter rectangle whose closed lifted graph lies in a compact subset of the diffeomorphism domain. It can be taken so small that all points just around the graph have a uniform lower bound on $|\det\partial_{(t,u)}P|$ and that the inverse is Lipschitz on a ball containing their images in its interior. Countably many such patches cover the regular points.

Fix one patch and one of the copies of $K$ from the gap construction, including the original if appropriate. Let $J$ be a level-$n$ active interval in this copy, with corresponding square $Q_J$ in the actual spatial coordinates of $H$. Let $D$ be a dyadic time interval of length $2^{-n}$, and suppose $D\times J$ is contained in the patch. Write $D'$ for the concentric open interval of half that length. For all sufficiently large $n$ we claim

$$
\{P(t,r_J,u):t\in D',\ u\in\operatorname{int}Q_J\}
\ \subset\ F(D\times J).
$$

For a target $z$ on the left, hold $z$ fixed and use the local inverse to vary $(t,u)$ with $r$. This is allowed uniformly for deep intervals by the $O(2^{-n})$ bound on the distance from the square to the path, compact containment and $|J|=O(4^{-n})$. From the midpoint of a level-$l$ interval pass to the midpoint of the child chosen by the ordinary quarter containing the current $u$. The changes in both $t$ and $u$ are at most $C4^{-l}$. For all $l\ge n$ this is less than the actual enlargement of the quarter, a fixed positive multiple of $3^{-l}$ in this copy. Thus $u$ stays in the successive squares. The total change in $t$ is $O(4^{-n})$, keeping it inside $D$. In the limit the nested intervals determine $r$ and the squares force $u=H(r)$. This proves the claim.

The left side is open, of volume at least $c|D||J|$ by the Jacobian lower bound and $a_n^2\ge4^{-n}$. Here $c>0$ is uniform in the patch for this fixed copy. Almost every parameter belongs to the active intersection of some copy and is a regular point. Such points lie in rectangles as above at arbitrarily fine levels, which proves the open-ball assertion on every subrectangle.

To prove absolute continuity, take a Borel volume-null set $N$ and put $B=F^{-1}(N)$. On every sufficiently deep rectangle as above the upper bound for images of subsets applied to $(D\times J)\setminus B$ gives

$$
|B\cap(D\times J)|\le(1-c')|D||J|
$$

for some uniform $c'>0$ in the fixed patch and copy. Let $B_0$ be the part of $B$ in this patch with $r$ in the active intersection of the fixed copy. Cover $B_0$ by an open subset of the patch of arbitrarily close area. The maximal sufficiently deep rectangles of the displayed type contained in the open set cover $B_0$ and have disjoint interiors, since both interval families are nested by level. Summing and taking the infimum gives $|B_0|\le(1-c')|B_0|$, hence $|B_0|=0$. Countably many patches and copies suffice. ∎

### A forcing concentrated at one slope

Make a continuous $2\pi$-periodic path $H$ by tracing $K$ forward and backward on the two halves of $[0,\pi/3]$, using affine changes of parameter, and imposing $H(r+\pi/3)=-H(r)$. The joins match since $K(0)=0$. Enumerate the distinct members of $\Lambda$ as $\lambda_j$, starting at $j=1$. At slope $\lambda_j$ use coordinates $t=a\in(0,2\pi)$ and $r=b-\lambda_j a$ modulo $2\pi$. Put

$$
\begin{aligned}
\varphi(t)&=[t(2\pi-t)]^5,\qquad
X=\varphi(t)(H_1(r)+tH_2(r)),\\
Y&=(\partial_t X+1.12X)/1.4,\qquad Z=\partial_t Y-X+Y,\\
f_j(t,r+\lambda_j t)&=D(\partial_t)X/1.4.
\end{aligned}
$$

Extend the fields by zero at the seam $a=0$. The two coefficients $\varphi(t)$ and $t\varphi(t)$ in $X$ and their first four derivatives vanish at both ends, so $f_j\in C^{1/2}$ and $D_{\lambda_j}f_j$ is continuous, even across the seam where $r$ may jump. Indeed on a single lift the shear is Lipschitz, and across the seam the bound follows by splitting the increment at the seam. The field $(X,Y,Z)$ solves the response equation everywhere at $\lambda_j$. Uniqueness of the bounded entire response identifies it with $V_{j,\lambda_j}$, where $V_{j,\lambda}$ denotes the response to $f_j$ at slope $\lambda$.

For $\lambda\ne\lambda_j$ write $h=e_3 f_j$ and $\mathcal R_\lambda h=\int_0^\infty e^{Bt}h(\theta-t\omega_\lambda)\,dt$. Integration by parts gives

$$
\partial_b V_{j,\lambda}
=\frac{h+\mathcal R_\lambda(Bh-D_{\lambda_j}h)}{\lambda-\lambda_j}.
$$

This follows first for $C^1$ data from $(\lambda-\lambda_j)\partial_b=D_\lambda-D_{\lambda_j}$ and then by uniform approximation of $H$ by smooth periodic paths, which preserves convergence of the flow derivatives of the inputs at $\lambda_j$. The equation gives the other derivative. In particular

$$
\|V_{j,\lambda}\|_{C^1}
\le C_j(1+|\lambda|)(1+|\lambda-\lambda_j|^{-1})
$$

with $C_j$ independent of $\lambda$.

### Superposition and the volume test

Choose positive weights $w_j$ so small that

$$
w_j\left(1+\|f_j\|_{C^{1/2}}+C_j+
\sum_{i<j}\|V_{j,\lambda_i}\|_{C^1}\right)\le 2^{-j}.
$$

Take $f=\rho\cos a+\cos(2a)+\cos b+\sum_j w_j f_j$ with $\rho\in(1,2)$ to be chosen. At $\lambda_j$ the sum of all the other responses is $C^1$ by the weights. The response is also $C^1$ outside $\overline\Lambda$. There it has rank two somewhere by the Fourier test of [Section 2.5](02-cantor.md). Indeed $H(r+\pi/3)=-H(r)$ forces the vertical indices of each $f_j$ to be $3$ modulo $6$. For $\ell\in\{1,2\}$ with $\ell\ne\lambda$, the coefficient of $\partial_a U_\lambda\times\partial_b U_\lambda$ at $(\ell,1)$ comes only from the two background modes $(\ell,0),(0,1)$, and is nonzero by [(4.3)](04-random.md#eq-rnd-v).

Fix a selected slope $\lambda_j$. Apply the invertible linear change of output coordinates

$$
u\longmapsto
(e_1^{\mathsf T}u,\ e_1^{\mathsf T}Bu,\ e_1^{\mathsf T}B^2u).
$$

The three rows are independent by the first two rows of $B$. Since $e_1^{\mathsf T}e_3=e_1^{\mathsf T}Be_3=0$, the transformed response in the above coordinates equals $P(t,r,H(r))$, with

$$
P(t,r,u)=W_j(t,r)+w_j\big[\mathcal J\varphi(t)\,u_1+
\mathcal J(t\varphi(t))\,u_2\big],\qquad
\mathcal J q=(q,q',q'')^{\mathsf T}.
$$

Here $W_j$ is the $C^1$ contribution of all other terms. The two jet columns without weights have cross product

$$
n(t)=\big(2(\varphi')^2-\varphi\varphi'',\ -2\varphi\varphi',\ \varphi^2\big).
$$

To apply the preceding result we need $n(t)\cdot\partial_t P(t,r,H(r))\ne0$ almost everywhere. This expression depends affinely on $\rho$. The coefficient of $\rho$ is $n(t)\cdot(q',q'',q''')$ where $q(t)=\operatorname{Re}(1.4 e^{it}/D(i))$ is the first coordinate of the response to $\cos a$. It is a nonzero analytic function. Indeed $q'''=-q'$ and $q',q''$ are sinusoids in quadrature. A polynomial combination of them vanishing on an interval vanishes everywhere by analyticity. Evaluating at the infinitely many zeros of $q'$ would force the coefficient $-2\varphi\varphi'$ of $q''$ to vanish identically, a contradiction.

Thus for almost every $(t,r)$ at most one $\rho$ is excluded. Fubini and countability give a common $\rho$ for which the determinant is nonzero almost everywhere at every selected slope. The shear preserves area. Applying the local result on each of the finitely many pieces of $H$ gives absolute continuity of the entire measure since the seams have zero area. Every open patch in the torus includes a subrectangle of such a piece. Its image contains an open ball. By continuity every image point is in the closure of the interior. All these conclusions persist under the invertible output change.

Finally fix any $\lambda\notin\Lambda$, possibly an accumulation point. Each finite partial response is $C^1$, and by the summable weights the transverse $1/2$-Hölder seminorm of the tail can be made smaller than any $\eta>0$. In flow coordinates cover the parameter square by rectangles of sides $\varepsilon$ along the flow and $(\varepsilon/\eta)^2$ vertically. The full flow derivative is bounded. The transverse increments cost at most $\varepsilon$ for the tail and $O_{\lambda,\eta}((\varepsilon/\eta)^2)$ for the finite sum. For all sufficiently small $\varepsilon$ the image diameters are at most $C\varepsilon$ with $C$ independent of $\eta$, and the number of rectangles is at most $C'\eta^2\varepsilon^{-3}$. Thus $\mathcal L^3(S_\lambda)\le C''\eta^2$. Letting $\eta\downarrow0$ proves the claimed equality of slope sets, also when the sum is finite or empty.

For every $1/2$-Hölder input the response satisfies $\mathcal L^3|_{S_\lambda}\le C\mu_\lambda$. Indeed in flow coordinates subdivide the parameter square into nested rectangles of sides $2\pi\,2^{-n}$ and $2\pi\,4^{-n}$. The cube of each image diameter is bounded by a constant times the parameter area of its rectangle. For a Borel set of states, cover its phase preimage in the parameter square by a relatively open set of area arbitrarily close to that of the preimage. Use the maximal such rectangles contained in the open set, which cover it and have disjoint interiors. The shear preserves area and parametrizes the torus once up to the boundary. Summing the image volume bounds and taking the infimum proves the measure inequality. This gives the claimed domination on the entire image. Scaling $f$ by a sufficiently small positive factor completes the proof. ∎

## 13.3 · Smooth time distributions by a direct Fourier estimate

<a id="thm-volume-fourier"></a>

### Theorem 13.3 · Simultaneous densities

Let $0<\alpha<1/2$, let $E\subset\mathbb R$ be nonempty and compact with upper box dimension $d<2\alpha$, and let $k\ge0$ be an integer. Suppose

$$
1+\frac{1}{\alpha+d/2}>2(3+k)+\frac{(4+k)d}{\alpha}.
\tag{13.3}
$$

There exists an arbitrarily small scalar $f\in C^\alpha$ for which every $\lambda\in E$ has a density $g_\lambda=d\mu_\lambda/d\mathcal L^3$ of class $C^k$. Its spatial derivatives through order $k$ are jointly continuous in $(\lambda,x)\in E\times\mathbb R^3$. Each $S_\lambda$ for $\lambda\in E$ contains an open ball, with a radius that can be chosen uniformly on $E$. Off $E$ the phase map is $C^1$ with rank two somewhere. Thus $V(f)=E$.

The inequality is sufficient for the Fourier proof. [Section 14](14-interior.md) treats a wider range. For any prescribed finite $k$ the choices $\alpha=1/(4(k+3))$ and $d=\alpha/4$ satisfy the hypotheses.

**Example.** Take $\alpha=1/10$, $k=0$ and

$$
E=\left\{1+\sum_{j\ge1}(u_j+4e_j)2^{-32j}:
u_j\in\{0,1\},\quad e_j=\mathbf 1_{\{j\text{ is a square}\}}\right\}.
$$

The first differing free digit controls the distance up to fixed factors, so $d=1/32$. The base-$2^{32}$ expansion recovers the nonperiodic square markers and has no ambiguity at terminating expansions. Every slope is irrational. Thus a single two-clock forcing gives an open ball in the closure and a continuous three-dimensional time density at each point of this Cantor set. At every other irrational slope the closure has dimension two.

### The random series and a two-point estimate

**Proof.** By strictness in [(13.3)](13-volume.md#thm-volume-fourier), choose numbers

$$
d<d'<2\alpha,\qquad
\alpha+d'/2<\gamma<1/2,\qquad p>(4+k)/\alpha,\qquad
Q=1+1/\gamma>6+2k+pd'.
$$

In the numerical example one can take $\gamma=1/8$, $p=50$ and $d'$ sufficiently close to $1/32$.

Use exactly the series [(4.1)](04-random.md#eq-rnd-profile), replacing the law of each independent real or imaginary coordinate by the same smooth, even probability density supported on $[-1,1]$. For example normalize $\exp(-1/(1-u^2))$ on $|u|<1$ and extend by zero. The upper box bound gives $N_n\le C2^{nd'}$, so

$$
\sum_{n\ge2}b_nN_n<\infty,\qquad b_n\ge c_\gamma 2^{-n\gamma}.
$$

The first assertion uses $d'<2\alpha$ and the second absorbs the factor $1/n$ into the strict exponent gap. The series converges absolutely for every realization. The bounded centered summands give the same grid and concentration estimate as in [Section 4.1](04-random.md#eq-rnd-profile), hence almost surely $f\in C^\alpha$ and [(4.2)](04-random.md#eq-rnd-continuity) holds. The absolute gradient convergence off $E$ and the rank test there also apply, since the low horizontal coefficients at $1,2$ are both nonzero almost surely.

For nearby phases $\theta=(a,b),\theta'=(a',b')$ use short signed differences

$$
s=a-a',\qquad r=b-b'-\lambda s,\qquad t=\max(|s|,|r|^\gamma).
$$

For every $N>0$ and all $\lambda\in E$ we claim the uniform estimate

$$
\left|\mathbb E\exp\!\left(-i\,\xi\cdot
(U_\lambda(\theta)-U_\lambda(\theta'))\right)\right|
\le C_N(1+|\xi|t)^{-N}
\qquad(\xi\in\mathbb R^3).
\tag{13.4}
$$

It suffices to find one independent scalar coordinate whose coefficient in the real projection $\xi\cdot(U_\lambda(\theta)-U_\lambda(\theta'))$ has modulus at least $c|\xi|t$. Condition on all other coordinates and integrate by parts in its smooth density. We may assume $t>0$ and $\xi\ne0$.

For $t=|s|$ use the first three horizontal modes of [(4.1)](04-random.md#eq-rnd-profile). The complex columns giving the response difference before taking real parts are

$$
2^{-l}v(l)e^{ila}(1-e^{-ils}),\qquad l=1,2,3.
$$

The chord factors have modulus at least $c|s|$ for small $s$. In general the matrix with columns $v(\tau+l)$, $l=1,2,3$, has bounded inverse uniformly for $|\tau|\le1/2$. By [(4.3)](04-random.md#eq-rnd-v) its numerator is a Vandermonde matrix in three distinct arguments after an invertible triangular change of rows, and its denominators are nonzero and bounded on the relevant compact interval. Thus at least one of the three projected complex columns has modulus $\ge c|\xi|t$. Its real or imaginary part gives the required scalar coefficient up to a fixed factor.

For $t=|r|^\gamma>|s|$, choose $q=2^n$ with $1\le q|r|<2$ and $p_0\in P_n$ with $|\tau|=|p_0+\lambda q|\le1/2$. Choose the phase neighborhood small enough, uniformly over compact $E$, that $n\ge3$ and $|s|<1/10$. Now the three columns are

$$
b_n2^{-l}v(\tau+l)e^{i((p_0+l)a+qb)}
\left(1-e^{-i(qr+(\tau+l)s)}\right),\qquad l=1,2,3.
$$

The absolute phase differences in the chords lie between $0.65$ and $2.35$. Hence the chord factors are bounded away from zero. Since $b_n\ge c|r|^\gamma$, the same inverse bound proves [(13.4)](13-volume.md#thm-volume-fourier).

### Summing over frequencies and slopes

Write $\widehat\mu_\lambda(\xi)=\int e^{-i\xi\cdot x}\,d\mu_\lambda(x)$. Partition the torus into finitely many cells small enough for [(13.4)](13-volume.md#thm-volume-fourier) to hold within each cell. Apply Cauchy–Schwarz to the sum of the cell integrals and then expand their squared moduli. For fixed first phase the change from the second phase to $(s,r)$ has absolute Jacobian one, and the sublevel area for $t\le u$ is at most $4u^{1+1/\gamma}$. Integrating [(13.4)](13-volume.md#thm-volume-fourier) on dyadic shells with $N>Q$ gives

$$
\mathbb E|\widehat\mu_\lambda(\xi)|^2\le C(1+|\xi|)^{-Q}
\qquad(\lambda\in E).
\tag{13.5}
$$

For each dyadic $R\ge1$, take an $R^{-p}$-net $E_R\subset E$ of cardinality at most $CR^{pd'}$. Bound the maximum squared by the sum of the squares and use [(13.5)](13-volume.md#thm-volume-fourier). Then

$$
\mathbb E\int_{R\le|\xi|<2R}
|\xi|^k\max_{\lambda\in E_R}|\widehat\mu_\lambda(\xi)|\,d\xi
\le C R^{3+k+(pd'-Q)/2}.
$$

The exponent is negative. By Tonelli the sum of the integrals over dyadic $R$ is finite almost surely. By [(4.2)](04-random.md#eq-rnd-continuity), approximating a slope by a net point changes the Fourier transform on this shell by at most $2 C_f R^{1-p\alpha}$. The extra weighted integral is at most $C C_f R^{4+k-p\alpha}$, again summable almost surely. Including the bounded frequencies we obtain

$$
\int_{\mathbb R^3}(1+|\xi|^k)
\sup_{\lambda\in E}|\widehat\mu_\lambda(\xi)|\,d\xi<\infty
$$

for a single realization satisfying all preceding almost sure conditions. Fourier inversion gives the densities. Differentiating under the integral and using dominated convergence gives joint continuity through order $k$ in the spatial variables.

Each continuous density is nonnegative and integrates to one. At a point of strict positivity, joint continuity gives a spatial ball of positivity for all slopes in a relative neighborhood. Finitely many such neighborhoods cover $E$, so the minimum radius is positive. Positivity on a ball puts that ball in the support. A final common rescaling preserves all conclusions. ∎

---

[← Observation time](12-observation.md) · [Article contents](README.md) · [Solid responses →](14-interior.md)
